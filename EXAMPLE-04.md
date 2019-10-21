# **Frequency Map Analysis (FMA)**

```Mathematica
(* Frequency Map Analysis (FMA) *)

(* In this example, basic FMA workflow is presented *)
(* FMA is based on accurate frequency computation for different parts of given signal (time variation, continuous variation of frequency in space can be used as well) *)
(* Here, FMA is performed for different sample length *)
(* Trajectories are computed for some number of iterations N, then frequency estimation is computed for the first N/2 and last N/2 iterations and frequency variation is observed *)
(* Example of FMA resolution refinement for frequency space is given together with some analysis of the results *)
```
```Mathematica
(* For all cases, initial conditions are generated on a rectangular grid in space of coordinates for small fixed values of momenta *)

(* Case-1 *)
(*    2^10 iterations are performed for all initial conditions *)
(*    For initials that stay inside aperture for all iterations, FMA is performed with 2nd order window and sample size equal to 2^10/2 using complex data *)
(*    Frequencies are defined as mean values *)
(*    FMA indicator is defined as the norm of frequency deviations *)

(* Case-2 *)
(*    2^12 iterations are performed for all initial conditions *)
(*    For initials that stay inside aperture for all iterations, FMA is performed with 2nd order window and sample size equal to 2^12/2 using complex data *)
(*    Frequencies are defined as mean values *)
(*    FMA indicator is defined as the norm of frequency deviations *)

(* Case-3 *)
(*    2^14 iterations are performed for all initial conditions *)
(*    For initials that stay inside aperture for all iterations, FMA is performed with 2nd order window and sample size equal to 2^14/2 using complex data *)
(*    Frequencies are defined as mean values *)
(*    FMA indicator is defined as the norm of frequency deviations *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* Define quadratic symplectic map with internal aperture (Henon) *)
(* MAP: {W,Q1,P1,Q2,P2} \[Rule] {W,Q1,P1,Q2,P2} *)
(* W            -- aperture flag (1 or 0) *)
(* Q1,P1,Q2,P2  -- canonical coordinates *)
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
				Greater[Q1^2+Q2^2,25.0],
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
				List[W,Q1,P1,Q2,P2]
			]
		],
		CompilationOptions -> List["ExpressionOptimization" -> True],
		CompilationTarget -> "C"
	]
] ;
```
```Mathematica
(* Case-1 *)
(* Intitial grid *)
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
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,2^10/2,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2^10,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			FMA = S$FMA[Transpose[Part[DAT,All,List[2,4]]+I*Part[DAT,All,List[3,5]]]] ;
			FRE = Map[Mean,First[FMA]] ;
			VAL = Log10[Plus[$MachineEpsilon,Last[FMA]]] ;
			Flatten[List[Part[POI,List[2,4]],FRE,VAL]]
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
Export["test_fma_data_1.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* 104872 *)
(* 0.417815 *)
(* test_fma_data_1.mx *)
```
```Mathematica
(* Case-2 *)
(* Intitial grid *)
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
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,2^12/2,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2^12,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			FMA = S$FMA[Transpose[Part[DAT,All,List[2,4]]+I*Part[DAT,All,List[3,5]]]] ;
			FRE = Map[Mean,First[FMA]] ;
			VAL = Log10[Plus[$MachineEpsilon,Last[FMA]]] ;
			Flatten[List[Part[POI,List[2,4]],FRE,VAL]]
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
Export["test_fma_data_2.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* 102708 *)
(* 0.409194 *)
(* test_fma_data_2.mx *)
```
```Mathematica
(* Case-3 *)
(* Intitial grid *)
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
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,2^14/2,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2^14,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			FMA = S$FMA[Transpose[Part[DAT,All,List[2,4]]+I*Part[DAT,All,List[3,5]]]] ;
			FRE = Map[Mean,First[FMA]] ;
			VAL = Log10[Plus[$MachineEpsilon,Last[FMA]]] ;
			Flatten[List[Part[POI,List[2,4]],FRE,VAL]]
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
Export["test_fma_data_3.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* 100709 *)
(* 0.401229 *)
(* test_fma_data_3.mx *)
```
```Mathematica
(* Import FMA test data *)
SetDirectory[NotebookDirectory[]] ;
DAT1 = Import["test_fma_data_1.mx"] ;  (* -- case-1 FMA data *)
DAT2 = Import["test_fma_data_2.mx"] ;  (* -- case-2 FMA data *)
DAT3 = Import["test_fma_data_3.mx"] ;  (* -- case-3 FMA data *)
Length[DAT1]
Length[DAT2]
Length[DAT3]
(* 104872 *)
(* 102708 *)
(* 100709 *)
```
```Mathematica
(* Use MaTeX for plot labels *)
(* https://github.com/szhorvat/MaTeX/releases *)
<< MaTeX` ;
```
```Mathematica
(* Case-1 (results) *)
(* FMA results are usually presented as a color plot in space of coordinates and space of frequencies where color indicates FMA index value *)
(* Note, in general frequency map is not a bijection, hence, folds can appear *)

(* FMA data in space of coordinates {{x_1,y_1,d_1},{x_2,y_2,d_2},...} *)
DAT = Part[DAT1,All,List[1,2,-1]] ;  
(* The first step is to set parameters *)
LEV = 0. ;                     (* -- FMA index level, this value will be used for initials that left the aperture *)
INT = List[-8.,-3.] ;          (* -- FMA index range, values outside of this range will be shifted to endpoints *)
HOR = List[-1.0,1.0] ;         (* -- horizontal interval *)
VER = List[0.0,1.0] ;          (* -- vertical interval *)
(* Binarize data *)
BIN = S$BINARIZE$REGION[
	500,                       (* -- number of bins to use for the horizontal plane *)
	500,                       (* -- number of bins to use for the vertical plane *)
	HOR,                       (* -- horizontal interval *)
	VER,                       (* -- vertical interval *)
	DAT,                       (* -- input data *)
	Rule["Level",LEV],         (* -- data default value *)
	Rule["Function",Max]       (* -- binarization function (function applied to points inside one bin) *)
] ;

(* Binarized data can be plotted with S$COLOR$PLOT[] function *)
(* Some global variables used by this function can be changed *)
S$COLOR$PLOT$LEVEL = LightGray ;                              (* -- (background) color for default index value *)
S$COLOR$PLOT$COLOR = List["SunsetColors","Reverse"] ;         (* -- color scheme *)
S$COLOR$PLOT$LIMIT = 3000 ;                                   (* -- binarized image size *)
S$COLOR$PLOT$PADDING = Times[40,List[List[1,1],List[1,1]]] ;  (* -- default image padding *)
(* Generate color plot *)
COR1 = S$COLOR$PLOT[
	LEV,                       (* -- default index value *)
	INT,                       (* -- index interval *)
	HOR,                       (* -- horizoltal interval *)
	VER,                       (* -- vertical interval *)
	BIN,                       (* -- binarized data *)
	Rule[ImageSize,500],       (* -- plot option(s) *)
	Rule[AspectRatio,1]
] ;

(* Generate color plot legend *)
LEG1 = S$COLOR$LEGEND[
	LEV,                       (* -- default index value *)
	INT,                       (* -- index interval *)
	COR1,                      (* -- color plot *)
	15                         (* -- horizontal to vertical ratio *)
] ;

(* FMA data in space of frequencies {{fx_1,fy_1,d_1},{fx_2,fy_2,d_2},...} *)
DAT = Part[DAT1,All,List[3,4,-1]] ;  
(* Set parameter *)
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[
	500,                       (* -- number of bins to use for the horizontal plane *)
	500,                       (* -- number of bins to use for the vertical plane *)
	HOR,                       (* -- horizoltal interval *)
	VER,                       (* -- vertical interval *)
	DAT,                       (* -- input data *)
	Rule["Level",LEV],         (* -- data default value *)
	Rule["Function",Max]       (* -- binarization function (function applied to points inside one bin) *)
] ;
(* Generate color plot *)
FRE1 = S$COLOR$PLOT[
	LEV,                       (* -- default index value *)
	INT,                       (* -- index interval *)
	HOR,                       (* -- horizoltal interval *)
	VER,                       (* -- vertical interval *)
	BIN,                       (* -- binarized data *)
	Rule[ImageSize,500],       (* -- plot option(s) *)
	Rule[AspectRatio,1]
] ;

(* Show result *)
FMA1 = Grid[
	List[
		List[
			Labeled[LEG1,MaTeX["\\log \\sqrt{(\\nu_{x,1}-\\nu_{x,2})^2 + (\\nu_{y,1}-\\nu_{y,2})^2}",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR1,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[FRE1,List[MaTeX["\\nu_x",Rule[Magnification,1.5]],MaTeX["\\nu_y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;
```
```Mathematica
(* Case-2 (results) *)
DAT = Part[DAT2,All,List[1,2,-1]] ;  
LEV = 0. ;                     
INT = List[-8.,-3.] ;          
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
COR2 = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG2 = S$COLOR$LEGEND[LEV,INT,COR2,15] ;

DAT = Part[DAT2,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
FRE2 = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;

FMA2 = Grid[
	List[
		List[
			Labeled[LEG2,MaTeX["\\log \\sqrt{(\\nu_{x,1}-\\nu_{x,2})^2 + (\\nu_{y,1}-\\nu_{y,2})^2}",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR2,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[FRE2,List[MaTeX["\\nu_x",Rule[Magnification,1.5]],MaTeX["\\nu_y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;
```
```Mathematica
(* Case-3 (results) *)
DAT = Part[DAT3,All,List[1,2,-1]] ;  
LEV = 0. ;                     
INT = List[-8.,-3.] ;          
HOR = List[-1.0,1.0] ;         
VER = List[0.0,1.0] ;          
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
COR3 = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG3 = S$COLOR$LEGEND[LEV,INT,COR3,15] ;

DAT = Part[DAT2,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
FRE3 = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;

FMA3 = Grid[
	List[
		List[
			Labeled[LEG3,MaTeX["\\log \\sqrt{(\\nu_{x,1}-\\nu_{x,2})^2 + (\\nu_{y,1}-\\nu_{y,2})^2}",Rule[Magnification,1.5]],Left,Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[COR3,List[MaTeX["x",Rule[Magnification,1.5]],MaTeX["y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]],
			Labeled[FRE3,List[MaTeX["\\nu_x",Rule[Magnification,1.5]],MaTeX["\\nu_y",Rule[Magnification,1.5]]],List[Bottom,Left],Rule[RotateLabel,True],Rule[Spacings,0]]
		]		
	],
	Alignment -> Center,
	Spacings  -> 0
] ;
```
```Mathematica
(* FMA results *)
(* As one can see from FMA plots, darker regions correspond to resonace and chaotic initial conditions *)
(* Effect of large FMA index for resonace initial conditions was discussed in previous example *)
(* Using larger samples can reduce this effect *)
(* If results seem suspicious further refinement can be performed *)
FMA1
FMA2
FMA3
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p01.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p02.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p03.png)
```Mathematica
(* Improved FMA plot resolution in frequency space *)
(* Since initial conditions are defined in space of coordinates, e.g. uniform grid as in this example, resolution in frequency space might be poor *)
(* To improve FMA plot resolution in frequency space one can try to generate initial conditions near points that correspond to a less dense region in frequency space (or in some region of interest) *)

(* The following procedure thus can be performed: *)
(* 1) Select points in frequency space (points in some region, close to some resonance or several resonances, points within some interval of FMA index value) *)
(* 2) Find corresponding points in coordinate space and perturb them randomly one or several times *)
(* 3) Filter perturbed points (e.g. keep only positive vertical coordinates) *)
(* 4) Perform FMA for perturbed points *)
(* 5) Add new data and check the result *)

(* Here resolution is improved for case-1 FMA *)

(* Alternatively, it is possible to use denser uniform grid or non-uniform grids in space of coordinates that is denser near DA boundary *)
```
```Mathematica
(* As an example, three regions will be used to improve FMA plot resolution in frequency space *) 
(* FMA is performed using Case-1 parameters) *)

(* Region-1: Rectangular region in frequency space *)
(* Select points for given region *)
REG1 = Select[DAT1,Function[And[LessEqual[0.366,Part[Slot[1],3],0.371],LessEqual[0.403,Part[Slot[1],4],0.408]]]] ;
(* Plot selected points *)
Grid[
	List[
		List[
			Show[COR1,ListPlot[Part[REG1,All,List[1,2]],PlotStyle->Red]],
			Show[FRE1,ListPlot[Part[REG1,All,List[3,4]],PlotStyle->Red],Graphics[List[EdgeForm[Black],White,Opacity[0],Rectangle[List[0.366,0.403],List[0.371,0.408]]]]]
		]
	]
]

(* Region-2: Points close to selected resonances *)
(* Using S$RESONANCE$PLOT[] two resonances were selected *)
RES1 = List[0,5,2] ;  (* -- 0*nu_x + 5*nu_y == 2 *)
RES2 = List[6,2,3] ;  (* -- 6*nu_x + 2*nu_y == 3 *)
(* Selection of points close to given resonance can be done witn S$SELECT[] function *) 
SEL1 = S$SELECT[      (* -- select point close to resonance *)
	RES1,             (* -- resonance *)
	5 10^-4,          (* -- distance to resonance in frequncy space *)
	DAT1,             (* -- FMA data *)
	List[3,4]         (* -- positions of frequencies within FMA data *)
] ;
SEL2 = S$SELECT[RES2,5 10^-4,DAT1,List[3,4]] ;
REG2 = Join[SEL1,SEL2] ;
(* Plot selected points *)
Grid[
	List[
		List[
			Show[COR1,ListPlot[Part[REG2,All,List[1,2]],PlotStyle->Blue]],
			Show[
				FRE1,
				ListPlot[Part[REG2,All,List[3,4]],PlotStyle->Blue],
				ContourPlot[{0*X+5*Y==2,6*X+2*Y==3},{X,0.,0.5},{Y,0.,0.5},ContourStyle->Black],
				PlotRange -> List[List[0.350,0.380],List[0.385,0.410]]
			]
		]
	]
]

(* Region-3: Points with large FMA index values *)
REG3 = Select[
	DAT1,
	Function[
		And[
			GreaterEqual[Part[Slot[1],-1],-4.0]
		]
	]
] ;
(* Plot selected points *)
Grid[
	List[
		List[
			Show[COR1,ListPlot[Part[REG3,All,List[1,2]],PlotStyle->Magenta]],
			Show[FRE1,ListPlot[Part[REG3,All,List[3,4]],PlotStyle->Magenta],PlotRange -> List[List[0.350,0.380],List[0.385,0.410]]]
		]
	]
]
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p04.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p05.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p06.png)
```Mathematica
(* Perturbation of initial conditions in space of coordinates can be done with S$REFINE$INITIALS[] function *)
(* Region-1 *)
(* Select coordinates *)
INI1 = Part[REG1,All,List[1,2]] ;
(* Perturb coordinates *)
INI1 = S$REFINE$INITIALS[  (* -- perturb initials *)
	40,                    (* -- number of repetitions *)
	0.01,                  (* -- perturbation strength  *)
	INI1                   (* -- initials to perturb *)
] ;
(* Filter initials *)
INI1 = DeleteCases[INI1,List[_,_?Negative]] ;
(* Generate full initial condition *)
INI1 = Map[
	Function[
		Block[
			{X,Y},
			{X,Y} = Slot[1] ;
			{1.0,X,10.^-10,Y,10.^-10}
		]
	],
	INI1
] ;
(* Region-2 *)
INI2 = Part[REG2,All,List[1,2]] ;
INI2 = S$REFINE$INITIALS[80,0.02,INI2] ;
INI2 = DeleteCases[INI2,List[_,_?Negative]] ;
INI2 = Map[
	Function[
		Block[
			{X,Y},
			{X,Y} = Slot[1] ;
			{1.0,X,10.^-10,Y,10.^-10}
		]
	],
	INI2
] ;
(* Region-3 *)
INI3 = Part[REG3,All,List[1,2]] ;
INI3 = S$REFINE$INITIALS[20,0.005,INI3] ;
INI3 = DeleteCases[INI3,List[_,_?Negative]] ;
INI3 = Map[
	Function[
		Block[
			{X,Y},
			{X,Y} = Slot[1] ;
			{1.0,X,10.^-10,Y,10.^-10}
		]
	],
	INI3
] ;
INI1//Length
INI2//Length
INI3//Length
(* 209986 *)
(* 141740 *)
(* 417178 *)
```
```Mathematica
(* Perform FMA for new initial conditions *)

(* Region-1 *)
INI = INI1 ;
INI = Developer`ToPackedArray[INI] ;
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,2^10/2,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2^10,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			FMA = S$FMA[Transpose[Part[DAT,All,List[2,4]]+I*Part[DAT,All,List[3,5]]]] ;
			FRE = Map[Mean,First[FMA]] ;
			VAL = Log10[Plus[$MachineEpsilon,Last[FMA]]] ;
			Flatten[List[Part[POI,List[2,4]],FRE,VAL]]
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
Export["test_fma_data_1_1.mx",DAT,"MX"]

(* Region-2 *)
INI = INI2 ;
INI = Developer`ToPackedArray[INI] ;
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,2^10/2,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2^10,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			FMA = S$FMA[Transpose[Part[DAT,All,List[2,4]]+I*Part[DAT,All,List[3,5]]]] ;
			FRE = Map[Mean,First[FMA]] ;
			VAL = Log10[Plus[$MachineEpsilon,Last[FMA]]] ;
			Flatten[List[Part[POI,List[2,4]],FRE,VAL]]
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
Export["test_fma_data_1_2.mx",DAT,"MX"]

(* Region-3 *)
INI = INI3 ;
INI = Developer`ToPackedArray[INI] ;
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,2^10/2,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2^10,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			FMA = S$FMA[Transpose[Part[DAT,All,List[2,4]]+I*Part[DAT,All,List[3,5]]]] ;
			FRE = Map[Mean,First[FMA]] ;
			VAL = Log10[Plus[$MachineEpsilon,Last[FMA]]] ;
			Flatten[List[Part[POI,List[2,4]],FRE,VAL]]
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
Export["test_fma_data_1_3.mx",DAT,"MX"]
(* 209986 *)
(* 1. *)
(* test_fma_data_1_1.mx *)
(* 138835 *)
(* 0.979505 *)
(* test_fma_data_1_2.mx *)
(* 397531 *)
(* 0.952905 *)
(* test_fma_data_1_3.mx *)
```
```Mathematica
(* Import saved data *)
DAT0 = Import["test_fma_data_1.mx"] ;
DAT1 = Import["test_fma_data_1_1.mx"] ;
DAT2 = Import["test_fma_data_1_2.mx"] ;
DAT3 = Import["test_fma_data_1_3.mx"] ;
```
```Mathematica
(* Check results *)

(* Initial FMA data *)
DAT = Part[DAT0,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] 

(* Initial FMA data and 1st region *)
DAT = Join[
	Part[DAT0,All,List[3,4,-1]],
	Part[DAT1,All,List[3,4,-1]]
] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] 

(* Initial FMA data and 2nd region *)
DAT = Join[
	Part[DAT0,All,List[3,4,-1]],
	Part[DAT2,All,List[3,4,-1]]
] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] 

(* Initial FMA data and 3rd region *)
DAT = Join[
	Part[DAT0,All,List[3,4,-1]],
	Part[DAT3,All,List[3,4,-1]]
] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] 

(* Initial FMA data and all regions *)
DAT = Join[
	Part[DAT0,All,List[3,4,-1]],
	Part[DAT1,All,List[3,4,-1]],
	Part[DAT2,All,List[3,4,-1]],
	Part[DAT3,All,List[3,4,-1]]
] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV],Rule["Function",Max]] ;
S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] 
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p07.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p08.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p09.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p10.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e04_p11.png)