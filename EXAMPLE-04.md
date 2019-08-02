# **Frequency Map Analysis (FMA)**

```Mathematica
(* Frequency Map Analysis *)

(* In this example, basic FMA workflow is presented *)
(* FMA is based on accurate frequency computation for different parts of given signal *)
(* Here, FMA is performed for different sample length and shifted window *)
(* Example of FMA resolution refinement for frequency space is given together with some analysis of the results *)
```
```Mathematica
(* For all cases, initial conditions are generated on a rectangular grid in space of coordinates for small fixed values of momenta *)

(* Case-1 *)
(*    2^11 iterations are performed for all initial conditions *)
(*    For initials that stay inside aperture for all iterations, FMA is performed with 2nd order window and sample size equal to 2^10 using complex data *)
(*    Frequencies are defined as mean values *)
(*    FMA indicator is defined as the norm of frequency deviations *)

(* Case-2 *)
(*    2^12 iterations are performed for all initial conditions *)
(*    For initials that stay inside aperture for all iterations, FMA is performed with 2nd order window and sample size equal to 2^11 using complex data *)
(*    Frequencies are defined as mean values *)
(*    FMA indicator is defined as the norm of frequency deviations *)

(* Case-3 *)
(*    2^16 iterations are performed for all initial conditions *)
(*    For initials that stay inside aperture for all iterations, FMA is performed with 2nd order window, sample size equal to 2^10 and window shift 40 using real data *)
(*    Frequencies are defined as mean values of corresponding frequency lists *)
(*    FMA indicator is defined by additional FMA for frequency lists with 2nd order window and sample size equal to 2^10 using real data *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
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
				Greater[Norm[List[Q1,Q2]],5.],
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
S$SET$VARIABLES[1,True,2,1024,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2048,1]] ;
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
DAT = ParallelMap[FUN,INI] ; // AbsoluteTiming
DAT = Developer`ToPackedArray[DAT] ;
Length[DAT]
N[Divide[Length[DAT],Length[INI]]]
(* Save result *)
SetDirectory[NotebookDirectory[]] ;
Export["test_fma_data_1.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* {179.571,Null} *)
(* 103707 *)
(* 0.413174 *)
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
S$SET$VARIABLES[1,True,2,2048,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[4096,1]] ;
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
DAT = ParallelMap[FUN,INI] ; // AbsoluteTiming
DAT = Developer`ToPackedArray[DAT] ;
Length[DAT]
N[Divide[Length[DAT],Length[INI]]]
(* Save result *)
SetDirectory[NotebookDirectory[]] ;
Export["test_fma_data_2.mx",DAT,"MX"]
(* 501 *)
(* 501 *)
(* 251001 *)
(* {300.494,Null} *)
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
S$SET$VARIABLES[1,False,2,1024,8,12,1024,Automatic] ;
(* Task function *)
(* After FMA with window shift list of frequencies is generated *)
(* For this list additional FMA is performed *)
(* If for some initial condition accuracy of frequency is high, then additional FMA is applied to numerical noise *)
(* To aviod this, small signal is added to frequency list *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE,ADD},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2^16,1]] ;
			If[SameQ[Chop[First[Last[DAT]]],0],Throw[Nothing]] ;
			FMA = First[S$FMA$SHIFT[40,Transpose[Part[DAT,All,List[2,4]]]]] ;
			FRE = Map[Mean,FMA] ;
			ADD = Times[N[Power[10,Times[Subtract[0,1],12]]],Sin[Times[2,Pi,Divide[EulerGamma,E],Range[Length[First[FMA]]]]]] ;
			FMA = Plus[FMA,ConstantArray[ADD,Plus[1,1]]] ;
			FMA = S$FMA[FMA] ;
			VAL = Log10[Plus[$MachineEpsilon,Last[FMA]]] ;
			Flatten[List[Part[POI,List[2,4]],FRE,VAL]]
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
Export["test_fma_data_3.mx",DAT,"MX"]	
(* 501 *)
(* 501 *)
(* 251001 *)
(* {119067.,Null} *)
(* 99303 *)
(* 0.395628 *)
test_fma_data_3.mx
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
(* 103707 *)
(* 102708 *)
(* 99303 *)
```
```Mathematica
(* Use MaTeX for plot labels *)
(* https://github.com/szhorvat/MaTeX/releases *)
<< MaTeX` ;
```
```Mathematica
(* Case-1 (results) *)
(* FMA results are usually presented as a color plot in space of coordinates and space of frequencies where color indicates FMA index value *)

(* FMA data in space of coordinates {{x_1,y_1,fma_1},{x_2,y_2,fma_2},...} *)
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
	Rule["Level",LEV]          (* -- data default value *)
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

(* FMA data in space of frequencies {{fx_1,fy_1,fma_1},{fx_2,fy_2,fma_2},...} *)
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
	Rule["Level",LEV]          (* -- data default value *)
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
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
COR2 = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG2 = S$COLOR$LEGEND[LEV,INT,COR2,15] ;

DAT = Part[DAT2,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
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
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
COR3 = S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] ;
LEG3 = S$COLOR$LEGEND[LEV,INT,COR3,15] ;

DAT = Part[DAT3,All,List[3,4,-1]] ;  
LEV = 0. ;           
INT = List[-8.,-3.] ;
HOR = List[0.350,0.380] ;
VER = List[0.385,0.410] ; 
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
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
(* For the 2nd case, where sample length was doubled, resonance regions are partially averaged out *)
(* The 3d case is the most accurate, but computationaly expensive *)
(* Normally it is more or less safe to use 10^3-10^5 iterations without window shift *)
(* If results seem suspicious further refinement can be performed *)
FMA1
FMA2
FMA3
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p1.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p2.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p3.png)
```Mathematica
(* Improve FMA plot resolution in frequency space *)
(* Since initial conditions are defined in space of coordinates, e.g. uniform grid as in this example, resolution in frequency space might be poor *)
(* To improve FMA plot resolution in frequency space one can try to generate initial conditions near points that correspond to a less dense region in frequency space (or in some region of interest) *)
(* The following procedure thus can be performed: *)
(* 1) Select points in frequency space (points in some region, close to some resonance or several resonances, points within some interval of FMA index value) *)
(* 2) Find corresponding points in coordinate space and perturb them randomly one or several times *)
(* 3) Filter perturbed points (e.g. keep only positive vertical coordinates) *)
(* 4) Perform FMA for perturbed points *)
(* 5) Add new data and check the result *)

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
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p4.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p5.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p6.png)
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
(* 209772 *)
(* 170958 *)
(* 211867 *)
```
```Mathematica
(* Perform FMA for new initial conditions *)

(* Region-1 *)
INI = INI1 ;
INI = Developer`ToPackedArray[INI] ;
(* Re-initialization *)
S$SET$VARIABLES[1,True,2,1024,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2048,1]] ;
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
DAT = ParallelMap[FUN,INI] ; // AbsoluteTiming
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
S$SET$VARIABLES[1,True,2,1024,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2048,1]] ;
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
DAT = ParallelMap[FUN,INI] ; // AbsoluteTiming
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
S$SET$VARIABLES[1,True,2,1024,8,12,1024,Automatic] ;
(* Task function *)
ClearAll[FUN] ;
FUN = Function[
	Catch[
		Block[
			{POI,DAT,FMA,VAL,FRE},
			POI = Slot[1] ;
			DAT = NestList[MAP,POI,Subtract[2048,1]] ;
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
DAT = ParallelMap[FUN,INI] ; // AbsoluteTiming
DAT = Developer`ToPackedArray[DAT] ;
Length[DAT]
N[Divide[Length[DAT],Length[INI]]]
(* Save result *)
SetDirectory[NotebookDirectory[]] ;
Export["test_fma_data_1_3.mx",DAT,"MX"]
(* {344.93,Null} *)
(* 209772 *)
(* 1. *)
(* test_fma_data_1_1.mx *)
(* {285.122,Null} *)
(* 168375 *)
(* 0.984891 *)
(* test_fma_data_1_2.mx *)
(* {335.412,Null} *)
(* 195601 *)
(* 0.923225 *)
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
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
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
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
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
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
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
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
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
BIN = S$BINARIZE$REGION[500,500,HOR,VER,DAT,Rule["Level",LEV]] ;
S$COLOR$PLOT[LEV,INT,HOR,VER,BIN,Rule[ImageSize,500],Rule[AspectRatio,1]] 
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p7.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p8.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p9.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p10.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e04p11.png)