# **Frequency identification**

```Mathematica
(* In this example, basic frequency identification is performed for synthetic signals and some related functions are discussed  *)
```
```Mathematica
(* Define test signals *)
(* Signal length *)
LEN = 4096 ;       
(* Main frequency *)                  
FRE = N[EulerGamma/E] ;
(* Test signal with one frequency *)
SG1 = Sin[2 Pi FRE Range[LEN]] ;    
(* Test signal with several frequencies (harmonics of the main frequency) *) 
SG2 = 1.0 Sin[2 Pi 1FRE Range[LEN]] + 0.1 Cos[2 Pi 2FRE Range[LEN]] + 0.01 Sin[2 Pi 3FRE Range[LEN]] + 0.001 Sin[2 Pi 4FRE Range[LEN]] ;
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* Re-initialization of basic variables and parameters *)
S$SET$VARIABLES[                         (* -- re-initiallization of basic variables and parameters *)
	1,                               (* -- signal sampling rate (integer) *)
	False,                           (* -- complex input signal flag (true or false) *)
	1,                               (* -- cosine window order (positive integer or real) *)
	1024,                            (* -- window length (integer) *)
	8,                               (* -- refined spectra interpolation order (integer) *)
	12,                              (* -- number of points to use in spectra interpolation (integer) *)
	1024,                            (* -- number of (randomly selected) points to use for signal fitting (integer) *)
	Automatic                        (* -- fitting method (valid method for ) LinearModelFit[], GeneralizedLinearModelFit[] or NonlinearModelFit[] *) 
] ;
S$PROCESS = Function[Subtract[Slot[1],Mean[Slot[1]]]] ;
(* Note that window length determines the number of data point used for frequency estimation *)
(* S$WINDOW$LENGTH points are taken for the given signal (starting from the head)*)
(* But S$PROCESS[] is applied to the full input signal *)
```
```Mathematica
(* Function S$SPECTRA[] can be used to generate amplitude Fourier spectra (or use Periodogram[]) *) 
(* Possible options: *)
S$SPECTRA//Options//TableForm
(* Compute spectra of test signals *)
FS1 = S$SPECTRA[Times[Take[S$PROCESS[SG1],S$WINDOW$LENGTH],S$WINDOW$DATA]] ;
FS2 = S$SPECTRA[Times[Take[S$PROCESS[SG2],S$WINDOW$LENGTH],S$WINDOW$DATA]] ;
(* Spectra peaks can be obtained with S$FIND$PEAKS[] function (interface to FindPeaks[] function) *) 
(* S$FIND$PEAKS[<NUM>,<DAT>] attempts to find up to <NUM> (integer) peaks for given data <DAT> (list of reals) and returns peak positions sorted by the data values *)
(* Search for 1 peak in 1st spectra and for 4 peaks in 2nd spectra *)
PP1 = S$FIND$PEAKS[1,FS1] 
PP2 = S$FIND$PEAKS[4,FS2]
(* Get peaks data *) 
PP1 = Point[Transpose[List[PP1,Part[FS1,PP1]]]] ;
PP2 = Point[Transpose[List[PP2,Part[FS2,PP2]]]] ;
(* Plot spectra and peak points *)
ListPlot[
	List[FS1,FS2],
	PlotRange -> All,
	AspectRatio -> 1/2,
	ImageSize -> 600,
	PlotTheme -> "Detailed",
	PlotStyle -> List[Red,Blue],
	Joined -> True,
	Epilog -> List[
		Black,
		PointSize[Large],
		PP1,
		PP2
	]
]
(* Normalized->False *)
(* FourierParameters->{-1,1} *)
(* Complex->False *)
(* {218} *)
(* {218,436,373,155} *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e01p1.png)
```Mathematica
(* Effect at low frequencies can be reduced with S$MEAN or S$WEIGHTED$MEAN function *) 
S$PROCESS = Function[Subtract[Slot[1],S$MEAN[Slot[1],1]]] ;
FS1 = S$SPECTRA[Times[Take[S$PROCESS[SG1],S$WINDOW$LENGTH],S$WINDOW$DATA]] ;
FS2 = S$SPECTRA[Times[Take[S$PROCESS[SG2],S$WINDOW$LENGTH],S$WINDOW$DATA]] ;
PP1 = S$FIND$PEAKS[1,FS1] 
PP2 = S$FIND$PEAKS[4,FS2]
PP1 = Point[Transpose[List[PP1,Part[FS1,PP1]]]] ;
PP2 = Point[Transpose[List[PP2,Part[FS2,PP2]]]] ;
PL1 = ListPlot[List[FS1,FS2], PlotRange -> List[All,List[-8,0]], AspectRatio -> 1/2, ImageSize -> 600, PlotTheme -> "Detailed", PlotStyle -> List[Red,Blue], Joined -> True, Epilog -> List[Black,PointSize[Large],PP1,PP2]] ;
S$PROCESS = Function[Subtract[Slot[1],S$WEIGHTED$MEAN[Slot[1]]]] ;
FS1 = S$SPECTRA[Times[S$PROCESS[Take[SG1,S$WINDOW$LENGTH]],S$WINDOW$DATA]] ;
FS2 = S$SPECTRA[Times[S$PROCESS[Take[SG2,S$WINDOW$LENGTH]],S$WINDOW$DATA]] ;
PP1 = S$FIND$PEAKS[1,FS1] 
PP2 = S$FIND$PEAKS[4,FS2]
PP1 = Point[Transpose[List[PP1,Part[FS1,PP1]]]] ;
PP2 = Point[Transpose[List[PP2,Part[FS2,PP2]]]] ;
PL2 = ListPlot[List[FS1,FS2], PlotRange -> List[All,List[-8,0]], AspectRatio -> 1/2, ImageSize -> 600, PlotTheme -> "Detailed", PlotStyle -> List[Red,Blue], Joined -> True, Epilog -> List[Black,PointSize[Large],PP1,PP2]] ;
Grid[List[List[PL1],List[PL2]]]
(* Set to default *)
S$PROCESS = Function[Subtract[Slot[1],Mean[Slot[1]]]] ;
(* {218} *)
(* {218,436,373,155} *)
(* {218} *)
(* {218,436,373,155} *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e01p2.png)
```Mathematica
(* The main function for frequency identification is S$FREQUENCY[] *)
(* It uses procedure similar to Laskar's NAFF to estimate frequencies (see code for detailed implementation) *)
(* Function S$FREQUENCY[] has two forms: *)

(* <OUT> = S$FREQUENCY[<SIG>]                   -- estimate main (with largest Fourier amplitude) frequency for given input signal <SIG> *)
(* <SIG> -- input signal (list) *)
(* <OUT> = {<FRE>,<CAS>,<BIN>} *)
(* <FRE> -- freuency estiomation *)
(* <CAS> -- exit case *)
(* <BIN> -- corresponding maximum bin in spectra *)

(* <OUT> = S$FREQUENCY[<NUM>,<SIG>]             -- estimate <NUM>'th Fourier peak frequency for given input signal <SIG> *)
(* <NUM> -- peak number (integer) *)
(* <SIG> -- input signal (list) *)
(* <OUT> = {<FRE>,<CAS>,<BIN>} *)
(* <FRE> -- freuency estiomation *)
(* <CAS> -- exit case *)
(* <BIN> -- corresponding maximum bin in spectra *)

(* If approximation of several frequencies is required it might be better to use signal reconstruction to achieve better accuracy (see the corresponding example) *)
```
```Mathematica
(* Estimate main frequency using the 1st form *)
(* Both variations of S$FREQUENCY[] return list with frequency estimation, execution case and bin position (see code source for description) *)
RS1 = S$FREQUENCY[SG1]
RS2 = S$FREQUENCY[SG2]
NumberForm[FRE,15]
NumberForm[First[RS1],15]
NumberForm[First[RS2],15]
(* Note that accuracy is better for the signal with one frequency due to the lack of aliasing *)
(* Usage of higher order windows, larger samples or higher frequency range reduces this effect *)
(* Signal reconstruction functions do not improve the accuracy of the first frequency *)
(* {0.212346,4,218} *)
(* {0.212346,4,218} *)
(* 0.212345776239378 *)
(* 0.212345776235882 *)
(* 0.212345776236045 *)
```
```Mathematica
(* The second form can be used to estimate several frequencies at once *)
(* Since frequency range is [0,1/2], frequencies that are present in SG2 are seen as: *)
List[FRE,2FRE,3FRE,4FRE]
REF = Abs[Mod[List[FRE,2FRE,3FRE,4FRE],Times[2,S$RANGE],Times[Subtract[0,1],S$RANGE]]]
RES = Map[Composition[First,Curry[S$FREQUENCY][SG2]]][Range[4]]
Subtract[REF,RES]
(* {0.212346,0.424692,0.637037,0.849383} *)
(* {0.212346,0.424692,0.362963,0.150617} *)
(* {0.212346,0.424692,0.362963,0.150616} *)
(* {3.33314*10^-12,2.26367*10^-10,-1.83909*10^-8,1.16489*10^-6} *)
```
```Mathematica
(* Accuracy vs window length *)
RES = Range[128,2048,128] ;
RES = Map[
	Function[
		Block[
			List[],
			S$SET$VARIABLES[1,False,1,Slot[1],8,12,1024,Automatic] ;
			List[Slot[1],Log10[Plus[$MachineEpsilon,Abs[Subtract[FRE,First[S$FREQUENCY[SG1]]]]]]]
		]
	],
	RES
] ;
RES//TableForm
(* 128	-8.15275 *)
(* 256	-9.68834 *)
(* 384	-9.57582 *)
(* 512	-11.0305 *)
(* 640	-10.8623 *)
(* 768	-10.8156 *)
(* 896	-12.5276 *)
(* 1024	-11.4563 *)
(* 1152	-11.6224 *)
(* 1280	-12.9695 *)
(* 1408	-11.8872 *)
(* 1536	-12.3148 *)
(* 1664	-13.2971 *)
(* 1792	-12.2536 *)
(* 1920	-13.0529 *)
(* 2048	-13.0229 *)
```
```Mathematica
(* Accuracy vs window order *)
(* Note that for the case of several frequencies (or presents noise) large value of window order can lead to accuracy reduction *)
RES = Range[0,10,1] ;
RES = Map[
	Function[
		Block[
			List[],
			S$SET$VARIABLES[1,False,Slot[1],256,8,12,1024,Automatic] ;
			List[Slot[1],Log10[Plus[$MachineEpsilon,Abs[Subtract[FRE,First[S$FREQUENCY[SG1]]]]]]]
		]
	],
	RES
] ;
RES//TableForm
(* 0	-5.0681 *)
(* 1	-9.68834 *)
(* 2	-12.8328 *)
(* 3	-15.3014 *)
(* 4	-15.5153 *)
(* 5	-15.6024 *)
(* 6	-14.8665 *)
(* 7	-14.7573 *)
(* 8	-15.3014 *)
(* 9	-15.4427 *)
(* 10	-15.4427 *)
```
```Mathematica
(* For the case when sampling rate equals to one, frequency resolution for input real signal is [0,1/2] *)
(* Frequency resolution for complex signals is [0,1] *)
(* Re-initialization *)
(* Use compex signal *)
S$SET$VARIABLES[1,True,1,1024,8,12,1024,Automatic] ;
(* Define test signals (complex) *)
(* Signal length *)
LEN = 4096 ;
(* Main frequency *)                         
FRE = N[EulerGamma/E] ;
(* Test signal with one frequency *)
SG1 = Sin[2 Pi FRE Range[LEN]] + I Cos[2 Pi FRE Range[LEN]] ;    
(* Test signal with severeal frequencies (harmonics of the main frequency) *) 
SG2 = 1.0   (Sin[2 Pi 1FRE Range[LEN]] + I Cos[2 Pi 1FRE Range[LEN]]) + 
      0.1   (Cos[2 Pi 2FRE Range[LEN]] - I Sin[2 Pi 2FRE Range[LEN]]) + 
      0.01  (Sin[2 Pi 3FRE Range[LEN]] + I Cos[2 Pi 3FRE Range[LEN]]) +
      0.001 (Sin[2 Pi 4FRE Range[LEN]] + I Cos[2 Pi 4FRE Range[LEN]]) ;
```
```Mathematica
(* Compute spectra and peaks *)
FS1 = S$SPECTRA[Times[Take[S$PROCESS[SG1],S$WINDOW$LENGTH],S$WINDOW$DATA],Rule["Complex",True]] ;
FS2 = S$SPECTRA[Times[Take[S$PROCESS[SG2],S$WINDOW$LENGTH],S$WINDOW$DATA],Rule["Complex",True]] ;
PP1 = S$FIND$PEAKS[1,FS1] 
PP2 = S$FIND$PEAKS[4,FS2] 
PP1 = Point[Transpose[List[PP1,Part[FS1,PP1]]]] ;
PP2 = Point[Transpose[List[PP2,Part[FS2,PP2]]]] ;
(* Plot *)
ListPlot[
	List[FS1,FS2],
	PlotRange -> All,
	AspectRatio -> 1/2,
	ImageSize -> 600,
	PlotTheme -> "Detailed",
	PlotStyle -> List[Red,Blue],
	Joined -> True,
	Epilog -> List[
		Black,
		PointSize[Large],
		PP1,
		PP2
	]
]
(* {218} *)
(* {218,436,653,871} *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e01p3.png)
```Mathematica
(* Estimate main frequency using the 1st form (note improved accuracy in comparison with [0,1/2] range for both signals) *)
NumberForm[FRE,15]
NumberForm[First[RS1],15]
NumberForm[First[S$FREQUENCY[SG1]],15]
NumberForm[First[RS2],15]
NumberForm[First[S$FREQUENCY[SG2]],15]
(* 0.212345776239378 *)
(* 0.212345776235882 *)
(* 0.212345776239381 *)
(* 0.212345776236045 *)
(* 0.212345776238824 *)
```
```Mathematica
(* Compute several frequencies *)
List[FRE,2FRE,3FRE,4FRE]
REF = Abs[Mod[List[FRE,2FRE,3FRE,4FRE],Times[2,S$RANGE],Times[Subtract[0,1],S$RANGE]]]
RES = Map[Composition[First,Curry[S$FREQUENCY][SG2]]][Range[4]]
Subtract[REF,RES]
(* {0.212346,0.424692,0.637037,0.849383} *)
(* {0.212346,0.424692,0.637037,0.849383} *)
(* {0.212346,0.424692,0.637037,0.849383} *)
(* {5.54223*10^-13,-5.26119*10^-11,-2.96482*10^-10,-1.69121*10^-9} *)
```
```Mathematica
(* Another way to improve frequency resolution (and accuracy) is to use a larger sampling rate *)

(* SR = 1 *)
RAT = 1 ;
LEN = RAT 4096 ;
FRE = N[EulerGamma/E] ;
SIG = Sin[2 Pi FRE Range[LEN]/RAT]  ;
S$SET$VARIABLES[RAT,False,1,RAT 256,8,12,1024,Automatic] ;
S$RANGE
RES = S$FREQUENCY[SIG]
Subtract[FRE,First[RES]]

(* SR = 2 *)
RAT = 2 ;
LEN = RAT 4096 ;
FRE = N[EulerGamma/E] ;
SIG = Sin[2 Pi FRE Range[LEN]/RAT] + I Cos[2 Pi FRE Range[LEN]/RAT] ;
S$SET$VARIABLES[RAT,False,1,RAT 256,8,12,1024,Automatic] ;
S$RANGE
RES = S$FREQUENCY[SIG]
Subtract[FRE,First[RES]]
(* 0.5 *)
(* {0.212346,4,55} *)
(* 2.04956*10^-10 *)
(* 1. *)
(* {0.212346,4,55} *)
(* -1.11386*10^-12 *)
```
```Mathematica
(* Prony's method can be used for frequency identification (and reconstruction) *)
(* For this method it's better to use small number of data points and even number of singular values to keep *)
LEN = 4096 ;
FRE = N[EulerGamma/E] ;
SIG = Sin[2 Pi FRE Range[LEN]]  ;

(* This function returns the list of singular values, exponents and signal model *)
List[SVL,EXP,MOD] = S$PRONY[  (* -- frequency estimation (reconstruction) with Prony's method  *)
	Take[SIG,128],            (* -- input signal *)
	2,                        (* -- number of singular values to keep (for a signal with one harmonic two singular values is sufficient) *)
	10.^-10                   (* -- real exponents cut off *)
] ;
NumberForm[FRE,15]
NumberForm[1/2 EXP//Im//Last,15]
MOD[s]
(* 0.212345776239378 *)
(* 0.212345776239378 *)
(* 1. Sin[2.66842 s] *)
```
```Mathematica
(* Prony's method for signal with several frequencies *)
LEN = 4096 ;
FRE = N[EulerGamma/E] ;
SIG = 1.0 Sin[2 Pi 1FRE Range[LEN]] + 0.1 Cos[2 Pi 2FRE Range[LEN]] + 0.01 Sin[2 Pi 3FRE Range[LEN]] + 0.001 Sin[2 Pi 4FRE Range[LEN]] ;
{SVL,EXP,MOD} = S$PRONY[
	Take[SIG,128],
	2*4,
	10.^-10
] ;
RES = Take[1/2EXP//Im,List[1,-1,2]]//Abs//Sort
REF = Abs[Mod[List[FRE,2FRE,3FRE,4FRE],Times[2,1/2],Times[Subtract[0,1],1/2]]]//Sort
Subtract[REF,RES]
MOD[s]
(* {0.150617,0.212346,0.362963,0.424692} *)
(* {0.150617,0.212346,0.362963,0.424692} *)
(* {1.69309*10^-15,1.38778*10^-16,-2.27596*10^-15,1.88738*10^-15} *)
(* 0.1 Cos[5.33683 s]-0.001 Sin[1.89271 s]+1. Sin[2.66842 s]-0.01 Sin[4.56112 s] *)
```
```Mathematica
(* Padding zeros can be done with S$PAD$ZEROS[] function *) 
(* Zeros should be padded after application of window *)

S$SET$VARIABLES[RAT,False,4,1024,8,12,1024,Automatic] ;

LEN = 1024 ;
FRE = N[EulerGamma/E] ;
SIG = Sin[2 Pi FRE Range[LEN]]  ;

SG1 = Times[S$PROCESS[SIG],S$WINDOW$DATA] ;
(* Pad 512 zeros to both sides *)
SG2 = S$PAD$ZEROS[1024,1024,SG1] ;

Periodogram[
	List[SG1,SG2],
	Joined -> False,
	AspectRatio -> 1,
	Frame -> True,
	Axes -> False,
	PlotStyle -> List[Red,Blue],
	PlotRange -> List[List[0.195,0.23],All]
]
(* Signal with padded zeros has better frequency resolution and frequency can be estimating without peak refinement and interpolation is better *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e01p4.png)