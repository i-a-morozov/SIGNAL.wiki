# **Fast Lyapunov Indicator (FLI)**

```Mathematica
(* Fast Lyapunov Indicator *)

(* In this example, basic FLI workflow is presented *)
(* FLI is based on evaluation of tangent vectors *)
(* One or several (orthonormal) deviation vectors can be used for FLI computation *)
(* Maximum number of orthonormal deviation vectors for the given system is equal to its phase space dimension *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* Several functions are available for FLI computation (see recommended reference or SRC_SIGNAL for implementation details) *)

(* <OUT> = S$FLI$ONE[<VEC>] -- compute FLI using one deviation vector *)
(* <VEC>                    -- deviation vector for all iterations, <VEC> = {<VEC_1>,<VEC_2>,...,<VEC_N>} *)
(* <OUT>                    -- list of (folded) FLI indicators *)

(* <OUT> = S$FLI$ALL[<VEC>] -- compute FLI using several deviation vectors *)
(* <VEC>                    -- sequence of deviation vectors for all iterations *)
(* <OUT>                    -- list of (folded) FLI indicators *)

(* <OUT> = S$FLI$LAS[<VEC>] -- compute FLI using several deviation vectors (or S$FLI[<VEC>]) *)
(* <VEC>                    -- sequence of deviation vectors for all iterations *)
(* <OUT>                    -- max FLI indicator *)

(* All FLI functions use S$FLI$FUN function (default is Max) for folding *) 
(* This function removes oscillations of FLI indicator *)
(* {<FLI_1>,<FLI_2>,<FLI_3>,...} => {<FLI_1>,S$FLI$FUN[{<FLI_1>,<FLI_2>}],S$FLI$FUN[{S$FLI$FUN[{<FLI_1>,<FLI_2>}],<FLI_3>}],...} *)
```
```Mathematica
(* Define quadratic symplectic map with internal aperture (Henon) with tangent dynamics *)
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
(* Compute FLI indicator (full list) for several initial conditions *)

(* Regular initial condition (red) *)
REG = Flatten[List[List[1.,0.05,0.,0.05,0.],N[IdentityMatrix[4]]]] ;                     (* -- generate initial condition including deviation vectors *)
REG = NestList[MAP,REG,2^16] ;                                                           (* -- iterate map *)
REG = Rest[REG] ;                                                                        (* -- drop initial condition from the list *)
REG = Map[Composition[Function[Partition[Slot[1],4]],Function[Drop[Slot[1],5]]],REG] ;    (* -- keep only deviation vectors and partition them *)
REG = Transpose[REG] ;                                                                   (* -- form sequence of deviation vectors *)
REG = Apply[S$FLI$ALL,REG] ;                                                             (* -- compute FLI list *)

(* Regular initial condition close to resonance (blue) *)
RES = Flatten[List[List[1.,0.1106,0.,0.54,0.0],N[IdentityMatrix[4]]]] ;
RES = NestList[MAP,RES,2^16] ;
RES = Rest[RES] ;
RES = Map[Composition[Function[Partition[Slot[1],4]],Function[Drop[Slot[1],5]]],RES] ;
RES = Transpose[RES] ;
RES = Apply[S$FLI$ALL,RES] ;

(* Chaotic initial condition (magenta) *)
CHA = Flatten[List[List[1.,0.6892500005,0.,0.1,0.0],N[IdentityMatrix[4]]]] ;
CHA = NestList[MAP,CHA,2^16] ;
CHA = Rest[CHA] ;
CHA = Map[Composition[Function[Partition[Slot[1],4]],Function[Drop[Slot[1],5]]],CHA] ;
CHA = Transpose[CHA] ;
CHA = Apply[S$FLI$ALL,CHA] ;

(* Plot result *)
ListPlot[
	List[REG,RES,CHA],
	PlotTheme -> "Detailed",
	ImageSize -> 800,
	AspectRatio -> 1/2,
	PlotStyle -> List[Red, Blue, Magenta]
]
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e06p1.png)
```Mathematica
(* Perform FLI for initial grid in space of coordinates  *)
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
			{POI,DAT,FLI},
			POI = Slot[1] ;                            
			DAT = NestList[MAP,POI,Subtract[2^12,1]] ; 
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			DAT = Rest[DAT] ;
			DAT = Map[Composition[Function[Partition[Slot[1],4]],Function[Drop[Slot[1],5]]],DAT] ;
			DAT = Transpose[DAT] ;
			FLI = Apply[S$FLI$LAS,DAT] ;
			Set[$HistoryLength,0] ;
			Clear[DAT] ;
			Flatten[List[Part[POI,List[2,4]],FLI]]
		]
	]
] ;
(* Run task *)
ClearSystemCache[] ;
Set[$HistoryLength,0] ;
DAT = ParallelMap[FUN,INI] ; // AbsoluteTiming
DAT = Developer`ToPackedArray[DAT] ;
Length[DAT]
N[Divide[Length[DAT],Length[INI]]]
(* Save result *)
SetDirectory[NotebookDirectory[]] ;
Export["test_fli_data_1.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* {543.68,Null} *)
(* 102708 *)
(* 0.409194 *)
(* test_fli_data_1.mx *)
```
```Mathematica
(* Load saved data *)
SetDirectory[NotebookDirectory[]] ;
DAT = Import["test_fli_data_1.mx"] ; 
```
```Mathematica
(* Plot sorted FLI values *)
ListPlot[
	Sort[Map[Last,DAT]],
	PlotTheme -> "Detailed",
	ImageSize -> 800,
	AspectRatio -> 1/2,
	PlotStyle -> Black,
	PlotRange -> All
]
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e06p2.png)
```Mathematica
(* Use MaTeX for plot labels *)
(* https://github.com/szhorvat/MaTeX/releases *)
<< MaTeX` ;
```
```Mathematica
(* Generate FLI color plot *)
(* Interval is selected based on the above plot *)
(* As it can be seen chaotic initial conditions mostly appear near the boundary of stability *)
(* Some resonance structure can still be seen for regular regions *)
(* Set FLI background level *)
LEV = 0. ;                    
(* Set FLI interval *) 
INT = List[5.,50.] ;
(* Set intervals for coordinates *)
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;
(* Data binarization *)
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
(* Generate color plot and legend *)
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;
(* Show result *)
FLI = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\log_{10} \\left(\\textrm{FLI}\\right)",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] 
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e06p3.png)