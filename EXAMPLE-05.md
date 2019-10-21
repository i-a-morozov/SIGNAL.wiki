# **Fractal Dimension Estimation (FDE)**

```Mathematica
(* Fractal Dimension Estimation (FDE) *)

(* In this example, basic FDE workflow is presented *)
(* FDE is based on the estimation of fractal dimension from power spectra length computed for different sample length *)
(* FDE returns dimension which for regular orbits should be close to one *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* FDE can be computed by S$FDE[] function that uses S$PSL[] function for spectra length computation *) 
(* S$PSL[<SIG>,<OPT>] -- compute power spectra length for given input signal <SIG> and option(s) <OPT> *)
S$PSL//Options
(* S$FDE[<RAN>,<SIG>,<OPT>] -- compute FDE for rangle of sample length <RAN> = {<LEN_1>,<LEN_2>,...}, input signal <SIG> and option(s) <OPT> *)
S$FDE//Options
(* S$FDE method can be "Fit" or "Correlation" *)
(* {WindowOrder->0,Standardize->True,Level->1.*10^-12,Complex->False} *)
(* {WindowOrder->0,Standardize->True,Level->1.*10^-12,Method->Fit,Complex->False} *)
```
```Mathematica
(* Define quadratic symplectic map with internal aperture (Henon) *)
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
			{W,Q1,P1,Q2,P2},
			{W,Q1,P1,Q2,P2} = X ;
			(* Check aperture and change flag *)
			If[
				Greater[Norm[List[Q1,Q2]],5.0],
				W = 0. ;
			] ;
			(* Iterate for valid flag value *)
			If[
				W > 0.5,
				List[
					W,
					(Cos[$Q1] + $A1 Sin[$Q1])Q1 + ($W(Q1^2-Q2^2)+P1) $B1 Sin[$Q1], 
					(Cos[$Q1] - $A1 Sin[$Q1])($W(Q1^2-Q2^2)+P1) - Q1 (1 + $A1^2)/$B1 Sin[$Q1], 
					(Cos[$Q2] + $A2 Sin[$Q2])Q2 + ($W(-2 Q1 Q2) + P2) $B2 Sin[$Q2], 
					(Cos[$Q2] - $A2 Sin[$Q2])($W(-2 Q1 Q2) + P2) - (1 + $A2^2)/$B2 Q2 Sin[$Q2]
				],
				{W,Q1,P1,Q2,P2}
			]
		],
		CompilationOptions ->  List["ExpressionOptimization" -> True],
		CompilationTarget -> "C"
	]
] ;
```
```Mathematica
(* Compute FDE for several initial conditions *)
(* Generate orbits *)
RES = NestList[MAP,List[1.,0.1106,0.,0.54,0.0],2^20-1] ;              (* -- regular trajectrory close to resonance *)
CHA = NestList[MAP,List[1.,0.6892500005,0.,0.1,0.0],2^20-1] ;         (* -- chaotic trajectory *)
(* Set signals (use 1st coordinate) *)
RES = First[Rest[Transpose[RES]]] ;
CHA = First[Rest[Transpose[CHA]]] ;
(* Compute FDE using samples defined by Range[100000,1000000,100000], i.e. spectra length is computed for 100000, 200000, ..., 1000000 points *)
(* As expected FDE for regular trajectory is close to one, while it is not the fact for chaotic case *)
S$FDE[Range[100000,1000000,100000],RES]
S$FDE[Range[100000,1000000,100000],CHA]
(* 0.998264 *)
(* 1.30757 *)
```
```Mathematica
(* Perform FDE for initial grid in space of coordinates *)
(* Initiallization and intitial grid *)
INI = Table[
	{1.0,X,10.^-10,Y,10.^-10},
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
			{POI,DAT,FDE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[100000,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			DAT = First[Rest[Transpose[DAT]]] ;
			FDE = S$FDE[Range[25000,100000,25000],DAT] ;
			Flatten[List[Part[POI,List[2,4]],FDE]]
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
(* Save result *)
SetDirectory[NotebookDirectory[]] ;
Export["test_fde_data_1.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* 98967 *)
(* 0.394289 *)
(* test_fde_data_1.mx *)
```
```Mathematica
(* Load saved data *)
SetDirectory[NotebookDirectory[]] ;
DAT = Import["test_fde_data_1.mx"] ; 
```
```Mathematica
(* Plot sorted FDE values *)
(* As it can be seen for some initial conditions FDE values deviate significantly from one (can be both greater and less then one) *)
ListPlot[
	Sort[Map[Last,DAT]],
	PlotTheme -> "Detailed",
	ImageSize -> 600,
	AspectRatio -> 1/2,
	PlotStyle -> Black,
	PlotRange -> All
]
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e05_p01.png)
```Mathematica
(* Plot trajectories *)
(* FDE < 1 *)
INI$1 = First[SortBy[DAT,Last]] ;
FDE$1 = Last[INI$1] ;
INI$1 = N[Flatten[List[1,Transpose[List[Take[INI$1,2],ConstantArray[10^-10,2]]]]]] ;
TRJ$1 = NestList[MAP,INI$1,2^14] ;
(* FDE > 1 *)
INI$2 = Last[SortBy[DAT,Last]] ;
FDE$2 = Last[INI$2] ;
INI$2 = N[Flatten[List[1,Transpose[List[Take[INI$2,2],ConstantArray[10^-10,2]]]]]] ;
TRJ$2 = NestList[MAP,INI$2,2^14] ;
(* FDE ~ 1 *)
INI$3 = First[SortBy[MapAt[Composition[Abs,Curry[Subtract][1]],DAT,List[All,-1]],Last]] ;
FDE$3 = Plus[1,Last[INI$3]] ;
INI$3 = N[Flatten[List[1,Transpose[List[Take[INI$3,2],ConstantArray[10^-10,2]]]]]] ;
TRJ$3 = NestList[MAP,INI$3,2^14] ;
(* Plot phase space trajectories *)
Grid[
	List[
		List[StringTemplate["FDE = ``"][FDE$1],Null],
		List[
			ListPlot[List[Part[TRJ$1,All,List[2,3]]],AspectRatio->1,PlotTheme->"Detailed",ImageSize->400,PlotStyle->Black,PlotRange->All],
			ListPlot[List[Part[TRJ$1,All,List[4,5]]],AspectRatio->1,PlotTheme->"Detailed",ImageSize->400,PlotStyle->Black,PlotRange->All]
		],
		List[StringTemplate["FDE = ``"][FDE$2],Null],
		List[
			ListPlot[List[Part[TRJ$2,All,List[2,3]]],AspectRatio->1,PlotTheme->"Detailed",ImageSize->400,PlotStyle->Black,PlotRange->All],
			ListPlot[List[Part[TRJ$2,All,List[4,5]]],AspectRatio->1,PlotTheme->"Detailed",ImageSize->400,PlotStyle->Black,PlotRange->All]
		],
		List[StringTemplate["FDE = ``"][FDE$3],Null],
		List[
			ListPlot[List[Part[TRJ$3,All,List[2,3]]],AspectRatio->1,PlotTheme->"Detailed",ImageSize->400,PlotStyle->Black,PlotRange->All],
			ListPlot[List[Part[TRJ$3,All,List[4,5]]],AspectRatio->1,PlotTheme->"Detailed",ImageSize->400,PlotStyle->Black,PlotRange->All]
		]				
	],
	Alignment -> Center
]
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e05_p02.png)
```Mathematica
(* Better indicator can be obtained if deviation from one is used *)
ListPlot[
	Sort[Abs[Subtract[Map[Last,DAT],1]]],
	PlotTheme -> "Detailed",
	ImageSize -> 600,
	AspectRatio -> 1/2,
	PlotStyle -> Black,
	PlotRange -> All
]
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e05_p03.png)
```Mathematica
BIN = Sort[Abs[Subtract[Map[Last,DAT],1]]] ;
Histogram[
	BIN,
	List[0,1,0.01],
	PlotRange -> All,
	PlotTheme -> "Detailed",
	ImageSize -> 600,
	AspectRatio -> 1/2,
	PlotRange -> All,
	ChartStyle -> Black
]
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e05_p04.png)
```Mathematica
(* Use MaTeX for plot labels *)
(* https://github.com/szhorvat/MaTeX/releases *)
<< MaTeX` ;
```
```Mathematica
(* Generate FDE color plot *)
(* Set FDE indicator background level *)
LEV = 0. ; 
(* Set FDE indicator interval (values outside this interval are shifted to endpoints) *)       
INT = List[0.,1.] ;
(* Set intervals for coordinates *)
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;
(* Data binarization *)
BIN = MapAt[Composition[Abs,Curry[Subtract][1]],DAT,List[All,-1]] ;
BIN = S$BINARIZE$REGION[500,500,HOR,VER,BIN,Rule["Level",LEV],Rule["Function",Mean]] ;
(* Generate color plot and legend *)
COR = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG = S$COLOR$LEGEND[LEV,INT,COR,15] ;
(* Plot result *)
FDE = Grid[
	List[
		List[
			Labeled[LEG,MaTeX["\\textrm{FDE}",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]],
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] 
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e05_p05.png)