# **signal.f90**

```Mathematica
(* File signal.f90 contains simplified FORTRAN implementation of S$FREQUENCY[] and S$NAFF[] functions *)
(* For frequncy computation input signal should have power of two length *)
(* Parameters should be modified in signal.f90 file before compilation *)
(* NUM -- signal length (integer) *)
(* FLA -- complex flag (integer), FLA=0(1) should be used for real(complex) input signal) *)
(* Real array of length 2*NUM is used in FORTRAN, i.e signal {x_1_r + i x_1_i, x_2_r + i x_2_i, ... } should be converted to {x_1_r, x_1_i, x_2_r, x_2_i, ... } *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
Get["CompiledFunctionTools`"] 
Get["CCompilerDriver`"] 
```

## FREQUENCY & FMA

```Mathematica
(* Re-initialization *)
S$SET$VARIABLES[1,False,2,1024,8,12,1024,Automatic] ;
```
```Mathematica
(* Define test signal and estimate frequency *)
FRE = 0.123456789 ;
SIG = 0.1 + Sin[2 Pi FRE Range[S$WINDOW$LENGTH]] ;
REF = First[S$FREQUENCY[SIG]]
FRE - REF
(* 0.123457 *)
(* 2.04003*10^-15 *)
```
```Mathematica
(* Generate and run external program *)
(* Parameters <NUM> = 1024 and <FLA> = 0 should be changed in signal.f90 file *)
(* Set directory *)
SetDirectory[NotebookDirectory[]] ;
(* Program *)
PRO = "
PROGRAM EXAMPLE
  USE SIGNAL
  IMPLICIT NONE
  REAL(RK),DIMENSION(2*NUM) :: ARR
  REAL(RK),DIMENSION(NUM) :: WIN
  REAL(RK) :: AVE
  INTEGER :: I
  ARR(1:2*NUM:2)=SIN(2._RK*PI*0.123456789_RK*REAL([(I,I=1,NUM,1)],RK))
  ARR(1:2*NUM:2)=ARR(1:2*NUM:2)+0.1_RK
  ARR(2:2*NUM:2)=0.0_RK
  CALL WINDOW_(2,WIN)
  AVE = SUM(WIN)
  WRITE(*,*) FREQUENCY_(AVE,WIN,ARR)
END PROGRAM EXAMPLE
" ;
(* Export program *)
Export["example.f90",PRO,"String"] ;
(* Compile *)
Run["gfortran -o example -O3 -ffast-math -march=native signal.f90 example.f90"] ;
(* Run *)
RES = RunProcess["./example","StandardOutput"] ;
RES = First[ImportString[RES,"List"]]
(* Check result *)
FRE-RES
(* Clean *)
Run["rm example example.f90 signal.mod"]
(* 0.123457 *)
(* 1.7264*10^-14 *)
(* 0 *)
```
```Mathematica
(* Generate library (frequency computation) *)
(* Parameters <NUM> = 1024 and <FLA> = 0 should be changed in signal.f90 file *)
(* Wrapper *)
(* Set directory *)
SetDirectory[NotebookDirectory[]] ;
WRA = "
#include \"WolframLibrary.h\"
#include \"WolframCompileLibrary.h\" 
DLLEXPORT mint WolframLibrary_getVersion(){
	return WolframLibraryVersion ;
}
DLLEXPORT int WolframLibrary_initialize(WolframLibraryData libData){
	return 0 ;
}			
extern \"C\" {
	mreal example_(mreal a[]) ;
} 	
EXTERN_C DLLEXPORT int example(WolframLibraryData libData, mint Argc, MArgument *Args, MArgument Res){
	MTensor signal ;
	double frequency ; 
	signal = MArgument_getMTensor(Args[0]) ;
	frequency = example_(MTensor_getRealDataMacro(signal)) ;
	MArgument_setReal(Res,frequency) ;
	return LIBRARY_NO_ERROR ;
}
" ;
(* Export wrapper *)
Export["wrapper.cc",WRA,"String"] ;
(* Program *)
PRO = "
FUNCTION EXAMPLE(SIG)
    USE SIGNAL
    IMPLICIT NONE
    REAL(RK) :: EXAMPLE
    REAL(RK), DIMENSION(2*NUM) :: SIG
    REAL(RK), DIMENSION(NUM) :: WIN
    REAL(RK) :: AVE
    CALL WINDOW_(2,WIN)
    AVE = SUM(WIN)
    EXAMPLE = FREQUENCY_(AVE,WIN,SIG)
END FUNCTION EXAMPLE
" ;
Export["example.f90",PRO,"String"] ;
(* Create library *)
CreateLibrary[
	{"wrapper.cc","signal.f90","example.f90"},
	"example",
	Rule["TargetDirectory",NotebookDirectory[]],
	Rule["CleanIntermediate",True],
	Rule["CompileOptions","-O3 -ffast-math -march=native"],
	Rule["Debug",False]
] ;
(* Load libray *)
ClearAll[LIB] ;
LIB = LibraryFunctionLoad[StringJoin[NotebookDirectory[],"example"],"example",List[List[Real,1]],Real] ;
(* Test library *)
RES = LIB[Flatten[N[Transpose[List[Re[SIG],Im[SIG]]]]]]
FRE - RES
(* Unload library *)
LibraryFunctionUnload[LIB]
Run["rm example.so example.f90 wrapper.cc"]
(* 0.123457 *)
(* 1.7264*10^-14 *)
(* 0 *)
```
```Mathematica
(* Generate library (FMA computation) *)
(* Parameters <NUM> = 512 and <FLA> = 1 should be changed in signal.f90 file *)
(* Wrapper *)
(* Set directory *)
SetDirectory[NotebookDirectory[]] ;
WRA = "
#include \"WolframLibrary.h\"
#include \"WolframCompileLibrary.h\" 
DLLEXPORT mint WolframLibrary_getVersion(){
	return WolframLibraryVersion ;
}
DLLEXPORT int WolframLibrary_initialize(WolframLibraryData libData){
	return 0 ;
}			
extern \"C\" {
	void fma_(mreal a[]) ;
} 		
EXTERN_C DLLEXPORT int fma(WolframLibraryData libData, mint Argc, MArgument *Args, MArgument Res){
	MTensor A ;
	A = MArgument_getMTensor(Args[0]) ;
    fma_(MTensor_getRealDataMacro(A)) ;
    MArgument_setMTensor(Res,A) ;
	return LIBRARY_NO_ERROR ;
}
" ;
(* Export wrapper *)
Export["wrapper.cc",WRA,"String"] ;
(* Program *)
PRO = "
SUBROUTINE FMA(DATA)
	USE SIGNAL
	IMPLICIT NONE
	REAL(RK), DIMENSION(5), INTENT(INOUT) :: DATA
	REAL(RK), DIMENSION(2) :: INITIAL
	REAL(RK), DIMENSION(2*NUM) :: Q1, P1, Q2, P2
	REAL(RK), PARAMETER :: F1 = TWO_PI*0.38_RK
	REAL(RK), PARAMETER :: F2 = TWO_PI*0.41_RK
	REAL(RK), PARAMETER :: COS1 = COS(F1)
	REAL(RK), PARAMETER :: SIN1 = SIN(F1)
	REAL(RK), PARAMETER :: COS2 = COS(F2)
	REAL(RK), PARAMETER :: SIN2 = SIN(F2)
	INTEGER :: I
	REAL(RK), DIMENSION(4) :: FRE
	REAL(RK), DIMENSION(2*NUM) :: SIGNAL
    REAL(RK), DIMENSION(NUM) :: WIN
    REAL(RK) :: TOT

	Q1(1) = DATA(1)
	P1(1) = 1.0E-10_RK
	Q2(1) = DATA(2)
	P2(1) = 1.0E-10_RK

	CALL WINDOW_(2,WIN)
    TOT = SUM(WIN)
	
	DO I=1,2*NUM-1,1
		IF((Q1(I)*Q1(I)+Q2(I)*Q2(I)).GE.25.0_RK)THEN
			DATA(1) = Q1(1)
			DATA(2) = Q2(1)
			DATA(3) = 0.0_RK
			DATA(4) = 0.0_RK
			DATA(5) = 0.0_RK
			RETURN
		ENDIF
		Q1(I+1) = Q1(I)*COS1+(P1(I)+Q1(I)*Q1(I)-Q2(I)*Q2(I))*SIN1
		P1(I+1) = (P1(I)+Q1(I)*Q1(I)-Q2(I)*Q2(I))*COS1-Q1(I)*SIN1
		Q2(I+1) = Q2(I)*COS2+(P2(I)-2.0_RK*Q1(I)*Q2(I))*SIN2
		P2(I+1) = (P2(I)-2.0_RK*Q1(I)*Q2(I))*COS2 - Q2(I)*SIN2
	END DO

	IF((Q1(2*NUM)*Q1(2*NUM)+Q2(2*NUM)*Q2(2*NUM)).GE.25.0_RK)THEN
		DATA(1) = Q1(1)
		DATA(2) = Q2(1)
		DATA(3) = 0.0_RK
		DATA(4) = 0.0_RK
		DATA(5) = 0.0_RK
		RETURN
	ENDIF
	
	SIGNAL(1:2*NUM:2) = Q1(1:NUM:1)
	SIGNAL(2:2*NUM:2) = P1(1:NUM:1)
	FRE(1) = FREQUENCY_(TOT,WIN,SIGNAL)

	SIGNAL(1:2*NUM:2) = Q1(NUM+1:2*NUM:1)
	SIGNAL(2:2*NUM:2) = P1(NUM+1:2*NUM:1)
    FRE(2) = FREQUENCY_(TOT,WIN,SIGNAL)

	SIGNAL(1:2*NUM:2) = Q2(1:NUM:1)
	SIGNAL(2:2*NUM:2) = P2(1:NUM:1)
	FRE(3) = FREQUENCY_(TOT,WIN,SIGNAL)

	SIGNAL(1:2*NUM:2) = Q2(NUM+1:2*NUM:1)
	SIGNAL(2:2*NUM:2) = P2(NUM+1:2*NUM:1)
    FRE(4) = FREQUENCY_(TOT,WIN,SIGNAL)

	DATA(1) = Q1(1)
	DATA(2) = Q2(1)
	DATA(3) = 0.5_RK*(FRE(1)+FRE(2))
	DATA(4) = 0.5_RK*(FRE(3)+FRE(4))
	DATA(5) = LOG10(SQRT((FRE(1)-FRE(2))**2 + (FRE(3)-FRE(4))**2)+1.E-16_RK)

END SUBROUTINE FMA
" ;
Export["fma.f90",PRO,"String"] ;
(* Create library *)
CreateLibrary[
	{"wrapper.cc","signal.f90","fma.f90"},
	"fma",
	Rule["TargetDirectory",NotebookDirectory[]],
	Rule["CleanIntermediate",True],
	Rule["CompileOptions","-O3 -ffast-math -march=native"],
	Rule["Debug",False]
] ;
(* Load libray *)
ClearAll[LIB] ;
LIB = LibraryFunctionLoad[StringJoin[NotebookDirectory[],"fma"],"fma",List[List[Real,1]],List[Real,1]] ;
(* Safety first *)
ClearAll[FUN] ;
FUN[VAR_] := LIB[VAR] /; Apply[And,Map[NumberQ,VAR]] ;
(* Test *)
FUN[List[10.^-10,10.^-10,0.,0.,0.]]
(* {1.*10^-10,1.*10^-10,0.38,0.41,-14.9171} *)
```
```Mathematica
(* Perfom FMA (compare with 2nd case in FMA example, run time was about 300s) *)
(* Intitial grid *)
INI = Table[
	{X,Y,0.,0.,0.},
	{X,-1.0,1.0,0.1/25},
	{Y,0.0,1.0,0.1/2/25}
] ;
INI//Length
INI//First//Length
INI = Flatten[INI,1] ;
Length[INI]
INI = Developer`ToPackedArray[INI] ;
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,512,8,12,512,Automatic] ;
(* Run *)
ClearSystemCache[] ;
Set[$HistoryLength,0] ;
OUT = ParallelMap[FUN,INI] ; 
OUT = DeleteCases[OUT,List[_,_,0.,0.,0.]] ;
OUT = Developer`ToPackedArray[OUT] ;
Length[OUT]
N[Divide[Length[OUT],Length[INI]]]
(* 501 *)
(* 501 *)
(* 251001 *)
(* 104870 *)
(* 0.417807 *)
```
```Mathematica
(* Unload *)
LibraryFunctionUnload[LIB]
(* Clean *)
Run["rm fma.so fma.f90 wrapper.cc"]
(* 0 *)
```
```Mathematica
(* Plot results *)
<< MaTeX` ;

DAT = Part[OUT,All,List[1,2,-1]] ;  
LEV = 0. ;                     
INT = List[-8.,-3.] ;          
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;

DAT = Part[OUT,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
FRE = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;

FMA = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log \\sqrt{(\\nu_{x,1}-\\nu_{x,2})^2 + (\\nu_{y,1}-\\nu_{y,2})^2}",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[FRE,List[MaTeX["\\nu_x",Rule[Magnification,1.5]],MaTeX["\\nu_y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] 
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e08_p01.png)
```Mathematica
(* 1st case FMA result (generated using 512 samples for frequency computation) *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e08_p02.png)
```Mathematica
(* Standalone FORTRAN program with OPENMP *)
(* Parameters <NUM> = 512 and <FLA> = 1 should be changed in signal.f90 file *)
(* Set directory *)
SetDirectory[NotebookDirectory[]] ;
(* Set initial grid *)
INI = Table[{1.0,X,0.0,Y,0.0},{X,-1.0,1.0,0.1/25},{Y,0.0,1.0,0.1/2/25}] ;
INI = Flatten[INI,1] ;
Length[INI]
INI = Developer`ToPackedArray[INI] ;
(* Export grid *)
Export["DATA",Flatten[INI],"Binary",Rule["DataFormat","Real64"]] ;
(* Main program *)
PRO = "
PROGRAM FMA_OMP

    USE SIGNAL

    IMPLICIT NONE
	 
    REAL(RK), PARAMETER :: F1 = TWO_PI*0.38_RK
    REAL(RK), PARAMETER :: F2 = TWO_PI*0.41_RK
    REAL(RK), PARAMETER :: COS1 = COS(F1)
    REAL(RK), PARAMETER :: SIN1 = SIN(F1)
    REAL(RK), PARAMETER :: COS2 = COS(F2)
    REAL(RK), PARAMETER :: SIN2 = SIN(F2)

    REAL(RK), DIMENSION(NUM) :: WIN
    REAL(RK) :: AVE
    
    INTEGER,PARAMETER :: GRID = 251001
    REAL(RK),DIMENSION(5,GRID) :: INPUT
    REAL(RK),DIMENSION(5,GRID) :: OUTPUT
    INTEGER :: I
	
    
	OPEN(UNIT=10,FILE=\"DATA\",ACCESS=\"STREAM\",FORM=\"UNFORMATTED\")
	READ(UNIT=10) INPUT
	CLOSE(UNIT=10)

    CALL WINDOW_(2,WIN)
	AVE = SUM(WIN)

    !$OMP PARALLEL DO
    DO I=1,GRID,1
        CALL FMA(AVE,WIN,INPUT(:,I),OUTPUT(:,I))
    END DO
    !$OMP END PARALLEL DO

    OPEN(UNIT=10,FILE=\"OUTPUT\",ACCESS=\"STREAM\",FORM=\"UNFORMATTED\")
    WRITE(UNIT=10) OUTPUT
    CLOSE(UNIT=10)

    CONTAINS

    PURE SUBROUTINE MAP(STATE)
        REAL(RK),DIMENSION(5),INTENT(INOUT) :: STATE
        IF (STATE(1).LT.0.5_RK) THEN
            RETURN
        END IF
        IF (STATE(2)**2+STATE(4)**2.GT.25.0_RK) THEN
            STATE(1) = 0.0_RK
            RETURN
        END IF
        STATE = [ &
            STATE(1),&
            STATE(2)*COS1+(STATE(3)+STATE(2)*STATE(2)-STATE(4)*STATE(4))*SIN1, &
            (STATE(3)+STATE(2)*STATE(2)-STATE(4)*STATE(4))*COS1-STATE(2)*SIN1, &
            STATE(4)*COS2+(STATE(5)-2.0_RK*STATE(2)*STATE(4))*SIN2, &
            (STATE(5)-2.0_RK*STATE(2)*STATE(4))*COS2-STATE(4)*SIN2 &
       ]
    END SUBROUTINE MAP

    PURE SUBROUTINE FMA(AVE,WIN,INP,OUT)
        REAL(RK),INTENT(IN)                   :: AVE
        REAL(RK),DIMENSION(NUM),INTENT(IN)    :: WIN
        REAL(RK),DIMENSION(5),INTENT(IN)      :: INP
        REAL(RK),DIMENSION(5),INTENT(INOUT)   :: OUT
        REAL(RK),DIMENSION(5)                 :: STA
        REAL(RK),DIMENSION(4)                 :: DAT
        REAL(RK),DIMENSION(5,2*NUM)           :: ORB
        REAL(RK),DIMENSION(2*NUM)             :: SIG
        INTEGER                               :: I
        STA=INP
        DO I=1,2*NUM,1
            CALL MAP(STA)
            ORB(:,I)=STA
        END DO
		OUT=0.0_RK
        OUT(1:2:1)=INP(2:4:2)
        IF(ORB(1,2*NUM)==1.0_RK)THEN
           SIG(1:2*NUM:2)=ORB(2,1:NUM:1)
           SIG(2:2*NUM:2)=ORB(3,1:NUM:1)
           DAT(1)=FREQUENCY_(AVE,WIN,SIG)
           SIG(1:2*NUM:2)=ORB(2,NUM+1:2*NUM:1)
           SIG(2:2*NUM:2)=ORB(3,NUM+1:2*NUM:1)
           DAT(2)=FREQUENCY_(AVE,WIN,SIG)
           SIG(1:2*NUM:2)=ORB(4,1:NUM:1)
           SIG(2:2*NUM:2)=ORB(5,1:NUM:1)
           DAT(3)=FREQUENCY_(AVE,WIN,SIG)
           SIG(1:2*NUM:2)=ORB(4,NUM+1:2*NUM:1)
           SIG(2:2*NUM:2)=ORB(5,NUM+1:2*NUM:1)
           DAT(4)=FREQUENCY_(AVE,WIN,SIG)
           OUT(3)=0.5_RK*(DAT(1)+DAT(2))
           OUT(4)=0.5_RK*(DAT(3)+DAT(4))
           OUT(5)=LOG10(1.E-16_RK+SQRT((DAT(1)-DAT(2))**2+(DAT(3)-DAT(4))**2))
        END IF
    END SUBROUTINE FMA

END PROGRAM FMA_OMP
" ;
(* Export *)
Export["fma.f90",PRO,"String"] ;
(* Compile *)
Run["gfortran -o fma -O3 -ffast-math -march=native -fopenmp signal.f90 fma.f90"]
(* Run *)
Run["export OMP_NUM_THREADS=48 && ulimit -s unlimited && ./fma"]
(* Import data *)
OUT = Import["OUTPUT","Binary",Rule["DataFormat",ConstantArray["Real64",5]]] ;
Length[OUT]
OUT = DeleteCases[OUT,List[_,_,0.,0.,0.]] ;
Length[OUT]
N[Divide[Length[OUT],Length[INI]]]
(* Clean *)
Run["rm fma fma.f90 signal.mod DATA OUTPUT"]
(* 251001 *)
(* 0 *)
(* 0 *)
(* 251001 *)
(* 104866 *)
(* 0.417791 *)
(* 0 *)
```
```Mathematica
(* Plot results *)
<< MaTeX` ;

DAT = Part[OUT,All,List[1,2,-1]] ;  
LEV = 0. ;                     
INT = List[-8.,-3.] ;          
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
S$COLOR$PLOT$COLOR = List["SunsetColors","Reversed"] ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;

DAT = Part[OUT,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
FRE = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;

FMA = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log \\sqrt{(\\nu_{x,1}-\\nu_{x,2})^2 + (\\nu_{y,1}-\\nu_{y,2})^2}",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[FRE,List[MaTeX["\\nu_x",Rule[Magnification,1.5]],MaTeX["\\nu_y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] 
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e08_p03.png)
```Mathematica
(* Standalone FORTRAN program with OPENACC (TESTED ON GTX 1070) *)
(* Parameters <NUM> = 512 and <FLA> = 1 should be changed in acc_signal.f90 file *)
(* Set directory *)
SetDirectory[NotebookDirectory[]] ;
(* Set initial grid *)
INI = Table[{1.0,X,0.0,Y,0.0},{X,-1.0,1.0,0.1/25},{Y,0.0,1.0,0.1/2/25}] ;
INI = Flatten[INI,1] ;
Length[INI]
INI = Developer`ToPackedArray[INI] ;
(* Export grid *)
Export["DATA",Flatten[INI],"Binary",Rule["DataFormat","Real64"]] ;
(* Main program *)
PRO = "
PROGRAM FMA_ACC

    USE SIGNAL

    IMPLICIT NONE
	 
    REAL(RK), PARAMETER :: F1 = TWO_PI*0.38_RK
    REAL(RK), PARAMETER :: F2 = TWO_PI*0.41_RK
    REAL(RK), PARAMETER :: COS1 = COS(F1)
    REAL(RK), PARAMETER :: SIN1 = SIN(F1)
    REAL(RK), PARAMETER :: COS2 = COS(F2)
    REAL(RK), PARAMETER :: SIN2 = SIN(F2)

    REAL(RK), DIMENSION(NUM) :: WIN
    REAL(RK) :: AVE
    
    INTEGER,PARAMETER :: GRID = 251001
    REAL(RK),DIMENSION(5,GRID) :: INPUT
    REAL(RK),DIMENSION(5,GRID) :: OUTPUT
    INTEGER :: I
	
    
	OPEN(UNIT=10,FILE=\"DATA\",ACCESS=\"STREAM\",FORM=\"UNFORMATTED\")
	READ(UNIT=10) INPUT
	CLOSE(UNIT=10)

    CALL WINDOW_(2,WIN)
	AVE = SUM(WIN)

    !$ACC PARALLEL LOOP COPYIN(AVE,WIN(NUM),INPUT(5,GRID)) COPYOUT(OUTPUT(5,GRID))
    DO I=1,GRID,1
        CALL FMA(AVE,WIN,INPUT(:,I),OUTPUT(:,I))
    END DO
    !$ACC END PARALLEL LOOP

    OPEN(UNIT=10,FILE=\"OUTPUT\",ACCESS=\"STREAM\",FORM=\"UNFORMATTED\")
    WRITE(UNIT=10) OUTPUT
    CLOSE(UNIT=10)

    CONTAINS

    PURE SUBROUTINE MAP(STATE)
		!$ACC ROUTINE SEQ
        REAL(RK),DIMENSION(5),INTENT(INOUT) :: STATE
        IF (STATE(1).LT.0.5_RK) THEN
            RETURN
        END IF
        IF (STATE(2)**2+STATE(4)**2.GT.25.0_RK) THEN
            STATE(1) = 0.0_RK
            RETURN
        END IF
        STATE = [ &
            STATE(1),&
            STATE(2)*COS1+(STATE(3)+STATE(2)*STATE(2)-STATE(4)*STATE(4))*SIN1, &
            (STATE(3)+STATE(2)*STATE(2)-STATE(4)*STATE(4))*COS1-STATE(2)*SIN1, &
            STATE(4)*COS2+(STATE(5)-2.0_RK*STATE(2)*STATE(4))*SIN2, &
            (STATE(5)-2.0_RK*STATE(2)*STATE(4))*COS2-STATE(4)*SIN2 &
       ]
    END SUBROUTINE MAP

    PURE SUBROUTINE FMA(AVE,WIN,INP,OUT)
		!$ACC ROUTINE SEQ
        REAL(RK),INTENT(IN)                   :: AVE
        REAL(RK),DIMENSION(NUM),INTENT(IN)    :: WIN
        REAL(RK),DIMENSION(5),INTENT(IN)      :: INP
        REAL(RK),DIMENSION(5),INTENT(INOUT)   :: OUT
        REAL(RK),DIMENSION(5)                 :: STA
        REAL(RK),DIMENSION(4)                 :: DAT
        REAL(RK),DIMENSION(5,2*NUM)           :: ORB
        REAL(RK),DIMENSION(2*NUM)             :: SIG
        INTEGER                               :: I
        STA=INP
        DO I=1,2*NUM,1
            CALL MAP(STA)
            ORB(:,I)=STA
        END DO
		OUT=0.0_RK
        OUT(1:2:1)=INP(2:4:2)
        IF(ORB(1,2*NUM)==1.0_RK)THEN
           SIG(1:2*NUM:2)=ORB(2,1:NUM:1)
           SIG(2:2*NUM:2)=ORB(3,1:NUM:1)
           DAT(1)=FREQUENCY_(AVE,WIN,SIG)
           SIG(1:2*NUM:2)=ORB(2,NUM+1:2*NUM:1)
           SIG(2:2*NUM:2)=ORB(3,NUM+1:2*NUM:1)
           DAT(2)=FREQUENCY_(AVE,WIN,SIG)
           SIG(1:2*NUM:2)=ORB(4,1:NUM:1)
           SIG(2:2*NUM:2)=ORB(5,1:NUM:1)
           DAT(3)=FREQUENCY_(AVE,WIN,SIG)
           SIG(1:2*NUM:2)=ORB(4,NUM+1:2*NUM:1)
           SIG(2:2*NUM:2)=ORB(5,NUM+1:2*NUM:1)
           DAT(4)=FREQUENCY_(AVE,WIN,SIG)
           OUT(3)=0.5_RK*(DAT(1)+DAT(2))
           OUT(4)=0.5_RK*(DAT(3)+DAT(4))
           OUT(5)=LOG10(1.E-16_RK+SQRT((DAT(1)-DAT(2))**2+(DAT(3)-DAT(4))**2))
        END IF
    END SUBROUTINE FMA

END PROGRAM FMA_ACC
" ;
(* Export *)
Export["fma.f90",PRO,"String"] ;
(* Compile *)
Run["pgfortran -o fma -fast -O3 -ta=nvidia signal.f90 fma.f90"]
(* Run *)
Run["export PGI_ACC_CUDA_HEAPSIZE=1000000000 && ulimit -s unlimited && ./fma"]
(* Import data *)
OUT = Import["OUTPUT","Binary",Rule["DataFormat",ConstantArray["Real64",5]]] ;
Length[OUT]
OUT = DeleteCases[OUT,List[_,_,0.,0.,0.]] ;
Length[OUT]
N[Divide[Length[OUT],Length[INI]]]
(* Clean *)
Run["rm fma fma.f90 fma.o signal.o signal.mod DATA OUTPUT"]
(* 251001 *)
(* 0 *)
(* 0 *)
(* 251001 *)
(* 104869 *)
(* 0.417803 *)
(* 0 *)
```
```Mathematica
(* Plot results *)
<< MaTeX` ;

DAT = Part[OUT,All,List[1,2,-1]] ;  
LEV = 0. ;                     
INT = List[-8.,-3.] ;          
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
S$COLOR$PLOT$COLOR = List["SunsetColors","Reversed"] ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;

DAT = Part[OUT,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
FRE = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;

FMA = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log \\sqrt{(\\nu_{x,1}-\\nu_{x,2})^2 + (\\nu_{y,1}-\\nu_{y,2})^2}",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[FRE,List[MaTeX["\\nu_x",Rule[Magnification,1.5]],MaTeX["\\nu_y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] 
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e08_p04.png)

## DECOMPOSITION

```Mathematica
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,4096,8,12,1024,Automatic] ;
```
```Mathematica
(* Define test signal and perform decomposition *)
FR1 = 0.123456789 ; CA1 = 1.000 ; SA1 = 0.500 ;
FR2 = 0.234567890 ; CA2 = 0.050 ; SA2 = 0.010 ;
FR3 = 0.345678901 ; CA3 = 0.001 ; SA3 = 0.001 ;

SIG = Range[S$WINDOW$LENGTH] ;

SIG = (CA1 + I SA1) Cos[2 Pi FR1 SIG] - I (CA1 + I SA1) Sin[2 Pi FR1 SIG] +
      (CA2 + I SA2) Cos[2 Pi FR2 SIG] - I (CA2 + I SA2) Sin[2 Pi FR2 SIG] +
      (CA3 + I SA3) Cos[2 Pi FR3 SIG] - I (CA3 + I SA3) Sin[2 Pi FR3 SIG] ;

REF = S$NAFF[3,SIG,10.^-10] ;
Chop[Subtract[Map[First,REF],List[FR1,FR2,FR3]]]
TableForm[Collect[Through[Map[Last,REF][T]],List[Cos[__],Sin[__]]]]
(* {0,0,0} *)
(* (1. +0.5 I) Cos[0.775702 T]+(0.5 -1. I) Sin[0.775702 T]
(0.05 +0.01 I) Cos[1.47383 T]+(0.01 -0.05 I) Sin[1.47383 T]
(0.001 +0.001 I) Cos[2.17196 T]+(0.001 -0.001 I) Sin[2.17196 T] *)
```
```Mathematica
(* Decomposition (FORTRAN) (NUM=4096 and FLA=1 in signal.f90) *)
SetDirectory[NotebookDirectory[]] ;
DAT = SIG ;
DAT = Flatten[Map[ReIm,SIG]] ;
Export["DATA",DAT,"Binary",Rule["DataFormat","Real64"]] ;
(* Program *)
PRO = "
PROGRAM EXAMPLE
  USE SIGNAL
  IMPLICIT NONE
  REAL(RK),DIMENSION(2*NUM) :: SIG
  REAL(RK),DIMENSION(NUM) :: WIN
  REAL(RK) :: AVE
  INTEGER :: I
  REAL(RK),DIMENSION(3) :: FRE, COS, SIN

  OPEN(UNIT=10,FILE=\"DATA\",ACCESS=\"STREAM\",FORM=\"UNFORMATTED\")
  READ(UNIT=10) SIG
  CLOSE(UNIT=10)

  CALL WINDOW_(2,WIN)
  AVE = SUM(WIN)
  CALL DECOMPOSITION_(AVE,WIN,SIG,3,FRE,COS,SIN)

  DO I=1,3
    WRITE(*,*) FRE(I),COS(I),SIN(I)
  END DO
  
END PROGRAM EXAMPLE
" ;
(* Export program *)
Export["example.f90",PRO,"String"] ;
(* Compile *)
Run["gfortran -o example -O3 -ffast-math -march=native signal.f90 example.f90"] 
(* Run *)
RES = RunProcess["./example","StandardOutput"] ;
RES = ImportString[RES,"Table"] ;
TableForm[RES]
Run["rm DATA example example.f90 signal.mod"]
(* 0 *)
(* 0.123457	1.	0.5 *)
(* 0.234568	0.05	0.01 *)
(* 0.345679	0.001	0.001 *)
(* 0 *)
```