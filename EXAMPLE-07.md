# **The Smaller and the Generalized Alignment Indices (SALI & GALI)**

```Mathematica
(* The Smaller and the Generalized Alignment Indices (SALI & GALI) *)

(* In this example, basic SALI & GALI workflow is presented *)
(* SALI & GALI are based on evaluation of (normalized at each iteration) tangent vectors *)
(* Two deviation (orthonormal) vectors can be used for SALI computation *)
(* Two or more deviation (orthonormal) vectors can be used for GALI computation *)
(* Maximum number of orthonormal deviation vectors for the given system is equal to its phase space dimension *)
(* SALI is equivalent to GALI(2), i.e. GALI computed using two deviation vectors *)
(* For SALI & GALI the quantity of interest is evolution of angles between deviation vectors *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* SALI indicator can be computed using  S$SALI[] function *)
(* <OUT> = S$SALI[{<VEC_1>,<VEC_2>}] *)
(* <VEC_I> -- deviation vector given at some iteration *)
(* <OUT> -- SALI indicator value *)

(* GALI indicator(s) can be computed using  S$GALI[] function *)
(* <OUT> = S$GALI[{<VEC_1>,<VEC_2>,...}] *)
(* <VEC_I> -- deviation vector given at some iteration *)
(* <OUT> -- GALI indicator value *)
(* GALI(2) = S$GALI[{<VEC_1>,<VEC_2>}] *)
(* GALI(3) = S$GALI[{<VEC_1>,<VEC_2>,<VEC_3>}] *)

(* Both S$SALI[] and S$GALI[] functions use S$INDEX$LEVEL parameter (some small number) which is added to actual indicator value *)
(* Default level value is: *)
S$INDEX$LEVEL
(* 1.*10^-14 *)
```
```Mathematica
(* Define quadratic symplectic map with internal aperture (Henon) with normalized tangent dynamics *)
(* Set map parameters *)
F1 = 2 Pi 0.38 ;
F2 = 2 Pi 0.41 ;
A1 = 0.0 ;
B1 = 1.0 ;
A2 = 0.0 ;
B2 = 1.0 ;
(* Generate compiled map *)
ClearAll[MAP] ;
MAP = With[
	{$Q1 = F1, $Q2 = F2, $W = 1.0, $A1 = A1, $B1 = B1, $A2 = A2, $B2 = B2},
	Compile[
		{{X,_Real,1}},
		Block[
			{W,Q1,P1,Q2,P2,V11,V12,V13,V14,V21,V22,V23,V24,V31,V32,V33,V34,V41,V42,V43,V44},
			{W,Q1,P1,Q2,P2,V11,V12,V13,V14,V21,V22,V23,V24,V31,V32,V33,V34,V41,V42,V43,V44} = X ;
			(* Check aperture and change flag *)
			If[
				Greater[Norm[List[Q1,Q2]],5.0],
				W = 0. ;
			] ;
			(* Iterate for valid flag value *)
			If[
				W > 0.5,
				(* Map & tangent map *)
				{W,Q1,P1,Q2,P2,V11,V12,V13,V14,V21,V22,V23,V24,V31,V32,V33,V34,V41,V42,V43,V44} = {
					W,
					$B1 (P1 + (Q1^2 - Q2^2) $W) Sin[$Q1] + Q1 (Cos[$Q1] + $A1 Sin[$Q1]),
					-((Q1 (1 + $A1^2) Sin[$Q1])/$B1) + (P1 + (Q1^2 - Q2^2) $W) (Cos[$Q1] - $A1 Sin[$Q1]),
					Q2 Cos[$Q2] + (P2 $B2 + Q2 ($A2 - 2 Q1 $B2 $W)) Sin[$Q2],
					-((Q2 (1 + $A2^2) Sin[$Q2])/$B2) + (P2 - 2 Q1 Q2 $W) (Cos[$Q2] - $A2 Sin[$Q2]),
					V11 Cos[$Q1] + ($B1 (V12 - 2 Q2 V13 $W) + V11 ($A1 + 2 Q1 $B1 $W)) Sin[$Q1],
					-((V11 (1 + $A1^2) Sin[$Q1])/$B1) + 2 Q1 V11 $W (Cos[$Q1] - $A1 Sin[$Q1]) + (V12 - 2 Q2 V13 $W) (Cos[$Q1] - $A1 Sin[$Q1]),
					V13 Cos[$Q2] + ($B2 (V14 - 2 Q2 V11 $W) + V13 ($A2 - 2 Q1 $B2 $W)) Sin[$Q2],
					-((V13 (1 + $A2^2) Sin[$Q2])/$B2) + (V14 - 2 (Q2 V11 + Q1 V13) $W) (Cos[$Q2] - $A2 Sin[$Q2]),
					V21 Cos[$Q1] + ($B1 (V22 - 2 Q2 V23 $W) + V21 ($A1 + 2 Q1 $B1 $W)) Sin[$Q1],
					-((V21 (1 + $A1^2) Sin[$Q1])/$B1) + 2 Q1 V21 $W (Cos[$Q1] - $A1 Sin[$Q1]) + (V22 - 2 Q2 V23 $W) (Cos[$Q1] - $A1 Sin[$Q1]),
					V23 Cos[$Q2] + ($B2 (V24 - 2 Q2 V21 $W) + V23 ($A2 - 2 Q1 $B2 $W)) Sin[$Q2],
					(V24 - 2 (Q2 V21 + Q1 V23) $W) Cos[$Q2] - (($A2 $B2 (V24 - 2 Q2 V21 $W) + V23 (1 + $A2^2 - 2 Q1 $A2 $B2 $W)) Sin[$Q2])/$B2,
					V31 Cos[$Q1] + ($B1 (V32 - 2 Q2 V33 $W) + V31 ($A1 + 2 Q1 $B1 $W)) Sin[$Q1],
					-((V31 (1 + $A1^2) Sin[$Q1])/$B1) + 2 Q1 V31 $W (Cos[$Q1] - $A1 Sin[$Q1]) + (V32 - 2 Q2 V33 $W) (Cos[$Q1] - $A1 Sin[$Q1]),
					V33 Cos[$Q2] + ($B2 (V34 - 2 Q2 V31 $W) + V33 ($A2 - 2 Q1 $B2 $W)) Sin[$Q2],
					(V34 - 2 (Q2 V31 + Q1 V33) $W) Cos[$Q2] - (($A2 $B2 (V34 - 2 Q2 V31 $W) + V33 (1 + $A2^2 - 2 Q1 $A2 $B2 $W)) Sin[$Q2])/$B2,
					V41 Cos[$Q1] + ($B1 (V42 - 2 Q2 V43 $W) + V41 ($A1 + 2 Q1 $B1 $W)) Sin[$Q1],
					-((V41 (1 + $A1^2) Sin[$Q1])/$B1) + 2 Q1 V41 $W (Cos[$Q1] - $A1 Sin[$Q1]) + (V42 - 2 Q2 V43 $W) (Cos[$Q1] - $A1 Sin[$Q1]),
					V43 Cos[$Q2] + ($B2 (V44 - 2 Q2 V41 $W) + V43 ($A2 - 2 Q1 $B2 $W)) Sin[$Q2],
					(V44 - 2 (Q2 V41 + Q1 V43) $W) Cos[$Q2] - (($A2 $B2 (V44 - 2 Q2 V41 $W) + V43 (1 + $A2^2 - 2 Q1 $A2 $B2 $W)) Sin[$Q2])/$B2
				} ;
				(* Normalization of deviation vectors *)
				{V11,V12,V13,V14} = {V11,V12,V13,V14}/Norm[{V11,V12,V13,V14}] ; 
				{V21,V22,V23,V24} = {V21,V22,V23,V24}/Norm[{V21,V22,V23,V24}] ; 
				{V31,V32,V33,V34} = {V31,V32,V33,V34}/Norm[{V31,V32,V33,V34}] ; 
				{V41,V42,V43,V44} = {V41,V42,V43,V44}/Norm[{V41,V42,V43,V44}] ; 
				{W,Q1,P1,Q2,P2,V11,V12,V13,V14,V21,V22,V23,V24,V31,V32,V33,V34,V41,V42,V43,V44},
				{W,Q1,P1,Q2,P2,V11,V12,V13,V14,V21,V22,V23,V24,V31,V32,V33,V34,V41,V42,V43,V44}
			]
		],
		CompilationOptions -> List["ExpressionOptimization" -> True],
		CompilationTarget -> "C"
	]
] ;
```
```Mathematica
(* Perform SALI & GALI for initial grid in space of coordinates *)
(* In this example SALI and GALI(2/3/4) are computed *)
(* MAP is iterated 2^10 times, then additional 2^8 iterations are performed and orbit history is recorded *)
(* For all recorded orbits SALI & GALI indicators are computed and minimum values are returned *)
(* Initiallization and intitial grid *)
INI = Table[
	Flatten[
		List[
			List[1.0,X,10.^-10,Y,10.^-10],                         (* -- normal initial condition with aperture flag *)
			Orthogonalize[RandomReal[List[-1,+1],List[4,4]]]       (* -- tangent part *)
		]
	],
	{X,-1.0,1.0,0.1/25},
	{Y,0.0,1.0,0.1/2/25}
] ;
INI//Length
INI//First//Length
INI = Flatten[INI,1] ;
Length[INI]
INI = Developer`ToPackedArray[INI] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,DV1,DV2,DV3,DV4,SAL,GAL},
			POI = Slot[1] ;                            
			DAT = Nest[MAP,POI,Subtract[2^10,1]] ; 
			If[SameQ[Chop[First[DAT]],0],Throw[Nothing]] ;
			DAT = NestList[MAP,DAT,Subtract[2^8,1]] ; 
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			DAT = Map[Composition[Function[Partition[Slot[1],4]],Function[Drop[Slot[1],5]]],DAT] ;
			List[DV1,DV2,DV3,DV4] = Transpose[DAT] ;
			SAL = Min[Map[S$SALI,Transpose[List[DV1,DV3]]]] ;
			GAL = List[
				Min[Map[S$GALI,Transpose[List[DV1,DV3]]]],
				Min[Map[S$GALI,Transpose[List[DV1,DV2,DV3]]]],
				Min[Map[S$GALI,Transpose[List[DV1,DV2,DV3,DV4]]]]
			] ;
			Flatten[List[Part[POI,List[2,4]],SAL,GAL]]
		]
	]
] ;
(* Run task *)
ClearSystemCache[] ;
Set[$HistoryLength,0] ;
DAT = ParallelMap[FUN,INI] ; 
DAT = Developer`ToPackedArray[DAT] ;
Length[DAT]
N[Divide[Length[DAT],Length[INI]]]
(* Save data *)
SetDirectory[NotebookDirectory[]] ;
Export["test_ali_data_1.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* 104466 *)
(* 0.416198 *)
(* test_ali_data_1.mx *)
```
```Mathematica
(* In this example T-GALI(MAX) is computed (compute 'time' required to reach given index level using all deviation vectors) *)
(* MAP is iterated up to 2^18 times *)
(* After each iteration apetrure is checked and GALI(4) is computed *)
(* If its value is less then 10^-10, the iteration loop is terminated and  number of iterations is returned *)
(* Initiallization and intitial grid *)
INI = Table[
	Flatten[
		List[
			List[1.0,X,10.^-10,Y,10.^-10],                         (* -- normal initial condition with aperture flag *)
			Orthogonalize[RandomReal[List[-1,+1],List[4,4]]]       (* -- tangent part *)
		]
	],
	{X,-1.0,1.0,0.1/25},
	{Y,0.0,1.0,0.1/2/25}
] ;
INI//Length
INI//First//Length
INI = Flatten[INI,1] ;
Length[INI]
INI = Developer`ToPackedArray[INI] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,ITR,DAT,GAL},
			POI = Slot[1] ;
			(* Iteration loop *)                            
			Do[
				List[
					POI = MAP[POI] ;
					If[SameQ[Chop[First[POI]],0],Throw[Nothing]] ;
					DAT = Composition[Function[Partition[Slot[1],4]],Function[Drop[Slot[1],5]]][POI] ;
					DAT = Transpose[DAT] ;
					GAL = S$GALI[DAT] ;
					If[
						LessEqual[GAL,N[Log10[Power[10,Times[Subtract[0,1],10]]]]],
						Throw[Flatten[List[Part[Slot[1],List[2,4]],N[ITR]]]] ;
					] ;
				],
				List[ITR,1,2^18]
			] ;
			(* Value is larger then given level for max number of iterations *)
			Flatten[List[Part[Slot[1],List[2,4]],N[2^18]]]
		]
	]
] ;
(* Run task *)
ClearSystemCache[] ;
Set[$HistoryLength,0] ;
DAT = ParallelMap[FUN,INI] ; 
DAT = Developer`ToPackedArray[DAT] ;
Length[DAT]
N[Divide[Length[DAT],Length[INI]]]
(* Save data *)
SetDirectory[NotebookDirectory[]] ;
Export["test_ali_data_2.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* 141728 *)
(* 0.564651 *)
(* test_ali_data_2.mx *)
```
```Mathematica
(* Load saved data *)
SetDirectory[NotebookDirectory[]] ;
DAT1 = Import["test_ali_data_1.mx"] ; 
DAT2 = Import["test_ali_data_2.mx"] ; 
```
```Mathematica
(* Use MaTeX for plot labels *)
(* https://github.com/szhorvat/MaTeX/releases *)
<< MaTeX` ;
```
```Mathematica
(* Generate color plots *)

(* SALI *)
DAT = Part[DAT1,All,List[1,2,3]] ;
LEV = 0. ;                     
INT = List[-10.,-2.] ;
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
S$COLOR$PLOT$COLOR = "SunsetColors" ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;
SALI = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log_{10} \\left(\\textrm{SALI}\\right)",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;

(* GALI(2) *)
DAT = Part[DAT1,All,List[1,2,4]] ;
LEV = 0. ;                     
INT = List[-10.,-2.] ;
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
S$COLOR$PLOT$COLOR = "SunsetColors" ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;
GALI2 = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log_{10} \\left(\\textrm{GALI(2)}\\right)",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;

(* GALI(3) *)
DAT = Part[DAT1,All,List[1,2,5]] ;
LEV = 0. ;                     
INT = List[-10.,-2.] ;
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
S$COLOR$PLOT$COLOR = "SunsetColors" ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;
GALI3 = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log_{10} \\left(\\textrm{GALI(3)}\\right)",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;

(* GALI(4) *)
DAT = Part[DAT1,All,List[1,2,6]] ;
LEV = 0. ;                     
INT = List[-10.,-2.] ;
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
S$COLOR$PLOT$COLOR = "SunsetColors" ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;
GALI4 = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log_{10} \\left(\\textrm{GALI(4)}\\right)",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;

(* T-GALI(MAX) *)
DAT = Part[DAT2,All,List[1,2,3]] ;
DAT = MapAt[Log10,DAT,List[All,-1]] ;
LEV = 0. ;                     
INT = Log10[List[2^10,2.^18]] ;
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
S$COLOR$PLOT$COLOR = "SunsetColors" ;
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;
TGALI = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log_{10} \\left(\\textrm{T-GALI(MAX)}\\right)",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;
```
```Mathematica
(* Show results *)
(* For SALI & GALI range of indicators was chosen to be [-10,-1], for T-GALI(MAX)  range of indicators was chosen to be [log10 2^10,log10 2^18] *)
(* SALI and GALI(2) *)
Grid[List[List[SALI,GALI2]]]
(* GALI(3) and GALI(4) *)
Grid[List[List[GALI3,GALI4]]]
(* T-GALI(MAX) *)
TGALI
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e07_p01.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e07_p02.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e07_p03.png)