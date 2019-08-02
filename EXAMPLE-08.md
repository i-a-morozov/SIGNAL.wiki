# **frequency.f90**

```Mathematica
(* File frequency.f90 contains simplified FORTRAN implementation of S$FREQUENCY[] function *)
(* Input signal (real or complex) should have power of two length *)
(* Parameters should be modified in FREQUENCY.F90 file *)
(* NUM -- signal length (integer) *)
(* FLA -- complex flag (integer), FLA=1(2) should be used for complex(real) input signal) *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
Get["CompiledFunctionTools`"] 
Get["CCompilerDriver`"] 
```
```Mathematica
(* Re-initialization *)
S$SET$VARIABLES[1,False,2,2048,8,12,1024,Automatic] ;
```
```Mathematica
(* Define test signal and estimate frequency *)
FRE = 0.123456789 ;
SIG = 0.1 + Sin[2 Pi FRE Range[S$WINDOW$LENGTH]] ;
REF = First[S$FREQUENCY[SIG]]
FRE - REF
(* 0.123457 *)
(* 3.46945*10^-16 *)
```
```Mathematica
(* Generate and run external program *)
(* Parameters <NUM> = 2048 and <FLA> = 2 should be changed in frequency.f90 file *)
(* Set directory *)
SetDirectory[NotebookDirectory[]] ;
(* Program *)
PRO = "
PROGRAM EXAMPLE
  USE FREQUENCY, ONLY: SEARCH
  IMPLICIT NONE
  INTEGER,PARAMETER :: RK=SELECTED_REAL_KIND(15,307)
  INTEGER,PARAMETER :: NUM = 2048
  REAL(RK),PARAMETER :: PI=3.141592653589793238460_RK
  REAL(RK),PARAMETER :: TWO_PI=2.0_RK*PI
  COMPLEX(RK),DIMENSION(NUM) :: ARR
  INTEGER :: I
  DO I=1,NUM,1
    ARR(I)=SIN(2._RK*PI*0.123456789_RK*REAL(I,RK))
  END DO
  ARR=ARR+0.1_RK
  WRITE(*,*) SEARCH(2,ARR)
END PROGRAM EXAMPLE
" ;
(* Export program *)
Export["example.f90",PRO,"String"] ;
(* Compile *)
Run["gfortran -o frequency -O3 -ffast-math -march=native frequency.f90 example.f90"] ;
(* Run *)
RES = RunProcess["./frequency","StandardOutput"] ;
RES = First[ImportString[RES,"List"]]
(* Check result *)
FRE-RES
(* 0.123457 *)
(* 2.27596*10^-15 *)
```
```Mathematica
(* Generate library (frequency computation) *)
(* Parameters <NUM> = 2048 and <FLA> = 2 should be changed in frequency.f90 file *)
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
	mreal task_(mcomplex a[]) ;
} 	
EXTERN_C DLLEXPORT int task(WolframLibraryData libData, mint Argc, MArgument *Args, MArgument Res){
	MTensor signal ;
	double frequency ; 
	signal = MArgument_getMTensor(Args[0]) ;
	frequency = task_(MTensor_getComplexDataMacro(signal)) ;
	MArgument_setReal(Res,frequency) ;
	return LIBRARY_NO_ERROR ;
}
" ;
(* Export wrapper *)
Export["wrapper.cc",WRA,"String"] ;
(* Program *)
PRO = "
FUNCTION TASK(SIGNAL)
	USE FREQUENCY, ONLY: SEARCH
	IMPLICIT NONE
	INTEGER,PARAMETER :: RK=SELECTED_REAL_KIND(15,307)
	INTEGER,PARAMETER :: NUM = 2048
        REAL(RK),PARAMETER :: PI=3.141592653589793238460_RK
        REAL(RK),PARAMETER :: TWO_PI=2.0_RK*PI
	REAL(RK) :: TASK
	COMPLEX(RK), DIMENSION(2048) :: SIGNAL
	TASK = SEARCH(2,SIGNAL)
	RETURN
END FUNCTION TASK
" ;
Export["task.f90",PRO,"String"] ;
(* Create library *)
Run["gfortran -c -O3 -ffast-math -march=native frequency.f90 task.f90"] ;
CreateLibrary[
	{"wrapper.cc","frequency.o","task.o"},
	"task",
	Rule["TargetDirectory",NotebookDirectory[]],
	Rule["CleanIntermediate",True],
	Rule["CompileOptions","-O3 -ffast-math -march=native"],
	Rule["Debug",False]
] ;
(* Load libray *)
ClearAll[LIB] ;
LIB = LibraryFunctionLoad[StringJoin[NotebookDirectory[],"task"],"task",List[List[Complex,1]],Real] ;
(* Test library *)
RES = LIB[SIG]
FRE - RES
(* Unload library *)
LibraryFunctionUnload[LIB]
(* 0.123457 *)
(* 2.27596*10^-15 *)
```
```Mathematica
(* Generate library (FMA computation) *)
(* Parameters <NUM> = 2048 and <FLA> = 1 should be changed in frequency.f90 file *)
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
	USE FREQUENCY, ONLY: SEARCH
	IMPLICIT NONE
	INTEGER,PARAMETER :: RK=SELECTED_REAL_KIND(15,307)
	INTEGER,PARAMETER :: NUM = 2048
        REAL(RK),PARAMETER :: PI=3.141592653589793238460_RK
        REAL(RK),PARAMETER :: TWO_PI=2.0_RK*PI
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
	COMPLEX(RK), DIMENSION(NUM) :: SIGNAL

	Q1(1) = DATA(1)
	P1(1) = 1.0E-10_RK
	Q2(1) = DATA(2)
	P2(1) = 1.0E-10_RK
	
	DO I=1,4096-1,1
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

	IF((Q1(4096)*Q1(4096)+Q2(4096)*Q2(4096)).GE.25.0_RK)THEN
		DATA(1) = Q1(1)
		DATA(2) = Q2(1)
		DATA(3) = 0.0_RK
		DATA(4) = 0.0_RK
		DATA(5) = 0.0_RK
		RETURN
	ENDIF
	
	SIGNAL = CMPLX(Q1(1:NUM:1),P1(1:NUM:1),RK)
	FRE(1) = SEARCH(2,SIGNAL)
	SIGNAL = CMPLX(Q1(NUM+1:2*NUM:1),P1(NUM+1:2*NUM:1),RK)
        FRE(2) = SEARCH(2,SIGNAL)
	SIGNAL = CMPLX(Q2(1:NUM:1),P2(1:NUM:1),RK)
	FRE(3) = SEARCH(2,SIGNAL)
	SIGNAL = CMPLX(Q2(NUM+1:2*NUM:1),P2(NUM+1:2*NUM:1),RK)
        FRE(4) = SEARCH(2,SIGNAL)

	DATA(1) = Q1(1)
	DATA(2) = Q2(1)
	DATA(3) = 0.5_RK*(FRE(1)+FRE(2))
	DATA(4) = 0.5_RK*(FRE(3)+FRE(4))
	DATA(5) = LOG10(SQRT((FRE(1)-FRE(2))**2 + (FRE(3)-FRE(4))**2)+1.E-16_RK)
END SUBROUTINE FMA
" ;
Export["fma.f90",PRO,"String"] ;
(* Create library *)
Run["gfortran -c  -O3 -ffast-math -march=native frequency.f90 fma.f90 "] ; 
CreateLibrary[
	{"wrapper.cc","frequency.o","fma.o"},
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
FUN[{10.^-10,10.^-10,0.,0.,0.}]
LibraryFunctionUnload[LIB]
(* {1.*10^-10,1.*10^-10,0.38,0.41,-14.6449} *)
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
S$SET$VARIABLES[1,True,2,2048,8,12,1024,Automatic] ;
(* Run *)
ClearSystemCache[] ;
Set[$HistoryLength,0] ;
OUT = ParallelMap[FUN,INI] ; // AbsoluteTiming
OUT = DeleteCases[OUT,List[_,_,0.,0.,0.]] ;
OUT = Developer`ToPackedArray[OUT] ;
Length[OUT]
N[Divide[Length[OUT],Length[INI]]]
(* 501 *)
(* 501 *)
(* 251001 *)
(* {60.2484,Null} *)
(* 102676 *)
(* 0.409066 *)
```
```Mathematica
(* Plot results *)
<< MaTeX` ;

DAT = Part[OUT,All,List[1,2,-1]] ;  
LEV = 0. ;                     
INT = List[-8.,-3.] ;          
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;

DAT = Part[OUT,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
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
![](https://github.com/i-a-morozov/WIKI/blob/master/e08p1.png)
```Mathematica
(* 2nd case FMA result *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e08p2.png)