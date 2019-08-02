# **Quasiperiodic decomposition**

```Mathematica
(* In this example, basic signal reconstruction is performed for synthetic signals and related functions are discussed *)
(* Signal reconstruction in most cases assumes quasiperiodic signals *)
(* But can be used for more general forms with dumping in some cases *)
(* Algorithms used for signal reconstruction are not identical with NAFF's procedure *)
(* In all cases, parameters of harmonics are obtained by fitting data for known set of frequencies or by Prony's method *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* The following functions for quasiperiodic decomposition of real signals are available: *)
(* S$QUASIPERIODIC$SUBTRACT[<ITR>,<TYP>,<SIG>]                        -- based on consecutive subtraction of the largest Fourier peak (with S$FREQUENCY[<SIG>]) *)
(* S$QUASIPERIODIC$PEAKS[<ITR>,<TYP>,<SIG>]                           -- reconstruction based on mutual identification of several peaks (with S$FREQUENCY[<NUM>,<SIG>]) *)
(* S$QUASIPERIODIC$HARMONICS$L1[<ORD>,<BAS>,<FAC>,<ERR>,<MET>,<SIG>]  -- reconstruction based on harmonic structure (signal has only harmonics of fundamental frequencies) using compressed sensing minimization *)
(* S$QUASIPERIODIC$HARMONICS$L2[<ORD>,<BAS>,<TYP>,<SIG>]              -- reconstruction based on harmonic structure (signal has only harmonics of fundamental frequencies) using quadratic minimization *)
(* S$PRONY[<SIG>,<NUM>,<TOL>]                                         -- reconstruction based on Prony's method *)
```
```Mathematica
(* Re-initialization  *)
S$SET$VARIABLES[1,False,2,4096,8,12,1024,Automatic] ;
S$PROCESS
(* #1-Mean[#1]& *)
```
```Mathematica
(* Define test (quasiperiodic) signal *)

(* Frequencies (main frequency and harmonics) *)
F1 = N[EulerGamma/E] ;
F2 = 2F1 ;
F3 = 3F1 ;
F4 = 4F1 ;
List[F1,F2,F3,F4] = Abs[Mod[List[F1,F2,F3,F4],Times[2,S$RANGE],Times[Subtract[0,1],S$RANGE]]]

(* Amplitudes *)
A1 = List[1.0,0.0]       ;
A2 = List[0.1,0.05]      ;
A3 = List[0.001,0.001]   ;
A4 = List[0.0001,0.0005] ;

SIG = A1.List[Sin[2 Pi F1 Range[S$WINDOW$LENGTH]],Cos[2 Pi F1 Range[S$WINDOW$LENGTH]]] +
	  A2.List[Sin[2 Pi F2 Range[S$WINDOW$LENGTH]],Cos[2 Pi F2 Range[S$WINDOW$LENGTH]]] +
	  A3.List[Sin[2 Pi F3 Range[S$WINDOW$LENGTH]],Cos[2 Pi F3 Range[S$WINDOW$LENGTH]]] +
	  A4.List[Sin[2 Pi F4 Range[S$WINDOW$LENGTH]],Cos[2 Pi F4 Range[S$WINDOW$LENGTH]]] ;
	  
(* Fourier amplitude spectra *)
SPE = S$SPECTRA[Times[S$WINDOW$DATA,S$PROCESS[SIG]]] ;
SPE = SPE /. X_ /; X <= -12. :> - 12. ;

(* Plot signal and spectra *)
(* Note the appearance of 'half-peak' for small frequencies caused by the combined effect of process and window function *)
(* In this example signal mean is zero, remove S$PROCESS to observe the effect on spectra *)
(* Also, try changing window order to observe the effect on spectra *)

ListPlot[
	SIG,
	AspectRatio -> 1/2,
	PlotTheme -> "Detailed",
	ImageSize -> 600,
	PlotStyle -> Black,
	ImagePadding -> 20,
	PlotRange -> All
]
ListPlot[
	SPE,
	AspectRatio -> 1/2,
	PlotTheme -> "Detailed",
	ImageSize -> 600,
	PlotStyle -> Black,
	ImagePadding -> 20,
	PlotRange -> All
]
(* {0.212346,0.424692,0.362963,0.150617} *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e02p1.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e02p2.png)
```Mathematica
(* S$QUASIPERIODIC$SUBTRACT *)
(* This function uses S$FREQUENCY[<SIG>] to estimate main frequency at each iteration *)
(* Use 5 iterations of consecutive largest Fourier peak subtraction *)
(* Note that the test signal has only 4 components, hence, the 5th component should be zero *)
SR1 = S$QUASIPERIODIC$SUBTRACT[   (* -- reconstruction based on consecutive subtraction of the largest Fourier peak *)
	5,                            (* -- number of iterations (integer), try to change this number and observe the result *)
	LinearModelFit,               (* -- minimization type (LinearModelFit, GeneralizedLinearModelFit or NonlinearModelFit) *)
	SIG                           (* -- input signal (list of reals) *)
] ;
(* S$QUASIPERIODIC$* functions return association with the following keys: *)
SR1["Information"]   (* -- contains minimization type, some parameters for the given type, execution case for S$FREQUENCY and flag showing monotonic behavior of amplitudes *)
SR1["Frequencies"]   (* -- list of frequencies for each component *)
SR1["Harmonics"]     (* -- estimated mean value and parameters *)
SR1["Function"]      (* -- model function *)
(* Compare estimated frequencies *)
Subtract[Most[SR1["Frequencies"]],List[F1,F2,F3,F4]]
(* {LinearModelFit,{{RSquared,1.},{AIC,-55018.2},{BIC,-54959.}},{4,4,4,4,4},True} *)
(*{0.212346,0.424692,0.362963,0.150617,0.212625} *)
(*{-1.36158*10^-14,{0.212346,{1.32737*10^-12,1.}},{0.424692,{0.05,0.1}},{0.362963,{0.001,0.001}},{0.150617,{0.0005,0.0001}},{0.212625,{8.13363*10^-14,-3.10195*10^-13}}} *)
(*-1.36158*10^-14+0.0005 Cos[0.946354 #1]+1.32737*10^-12 Cos[1.33421 #1]+8.13363*10^-14 Cos[1.33596 #1]+0.001 Cos[2.28056 #1]+0.05 Cos[2.66842 #1]+0.0001 Sin[0.946354 #1]+1. Sin[1.33421 #1]-3.10195*10^-13 Sin[1.33596 #1]+0.001 Sin[2.28056 #1]+0.1 Sin[2.66842 #1]& *)
(*{-1.11022*10^-16,-5.55112*10^-17,3.88578*10^-16,5.55112*10^-16} *)
```
```Mathematica
(* S$QUASIPERIODIC$PEAKS *)
(* Use 5 peaks for reconstruction *)
SR2 = S$QUASIPERIODIC$PEAKS[      (* -- reconstruction based on mutual identification of several peaks *)
	5,                            (* -- number of peaks to use (integer) *)
	NonlinearModelFit,            (* -- minimization type *)
	SIG                           (* -- input signal *)
] ;
SR2["Information"]   (* -- contains minimization type, some parameters for a given type, execution case for S$FREQUENCY and flag showing monotonic behavior of amplitudes *)
SR2["Frequencies"]   (* -- list of frequencies for each component *)
SR2["Harmonics"]     (* -- estimated mean value and parameters *)
SR2["Function"]      (* -- model function *)
(* Compare estimated frequencies *)
Subtract[Most[SR2["Frequencies"]],List[F1,F2,F3,F4]]
(* {NonlinearModelFit,{{RSquared,1.},{AIC,-53688.},{BIC,-53628.8}},{4,4,4,4,4},True} *)
(*{0.212346,0.424692,0.362963,0.150617,0.285466} *)
(*{1.67688*10^-14,{0.212346,{1.32973*10^-12,1.}},{0.424692,{0.05,0.1}},{0.362963,{0.001,0.001}},{0.150617,{0.0005,0.0001}},{0.285466,{-1.90269*10^-14,2.43645*10^-14}}} *)
(*1.67688*10^-14+0.0005 Cos[0.946354 #1]+1.32973*10^-12 Cos[1.33421 #1]-1.90269*10^-14 Cos[1.79364 #1]+0.001 Cos[2.28056 #1]+0.05 Cos[2.66842 #1]+0.0001 Sin[0.946354 #1]+1. Sin[1.33421 #1]+2.43645*10^-14 Sin[1.79364 #1]+0.001 Sin[2.28056 #1]+0.1 Sin[2.66842 #1]& *)
(*{-1.11022*10^-16,2.77556*10^-16,-8.00471*10^-14,-1.72001*10^-13} *)
```
```Mathematica
(* S$QUASIPERIODIC$HARMONICS$L1 *)
(* This function requires the list of known fundamental frequencies and uses the assumption of quasiperiodic structure *)
(* In our example only harmonics of fundamental frequencies are present and amplitudes of harmonic decrease *)
(* F1 is the fundamental frequency (if it's not known S$FREQUENCY can be used to estimate it (frequency with largest amplitude is assumed to be the fundamental frequency)) *)
FUN = First[S$FREQUENCY[SIG]] ;
SR3 = S$QUASIPERIODIC$HARMONICS$L1[
	20,                                  (* -- max order of harmonics, order of harmonic H = N_1 F_1 + N_2 F_2 + ... is defined as |N_1| + |N_2| + ... *)
	List[FUN],                           (* -- list of fundamental frequencies *)
	0.8,                                 (* -- factor (should be less or equal to one) *)
	10.^-10,                             (* -- error parameter for S$ORTHOGONAL$MATCHING$PURSUIT[] function  *)
	S$ORTHOGONAL$MATCHING$PURSUIT,       (* -- method, only S$ORTHOGONAL$MATCHING$PURSUIT is avalible *)
	SIG                                  (* -- signal *)
] ;

SR3["Information"]   (* -- total number of harmonics, method, number of harmonics/non-zero harmonics *)
SR3["Frequencies"]   (* -- list of frequencies for each component *)
SR3["Harmonics"]     (* -- estimated mean value and parameters *)
SR3["Function"]      (* -- model function *)
(* {20,S$ORTHOGONAL$MATCHING$PURSUIT,{20,4}} *)
(* {0.212346,0.424692,0.362963,0.150617} *)
(* {0.,{0.212346,{0.,1.}},{0.424692,{0.05,0.1}},{0.362963,{0.001,0.001}},{0.150617,{0.0005,0.0001}}} *)
(* Function[S$PAR,0. +0.0005 Cos[0.946354 S$PAR]+0.001 Cos[2.28056 S$PAR]+0.05 Cos[2.66842 S$PAR]+0.0001 Sin[0.946354 S$PAR]+1. Sin[1.33421 S$PAR]+0.001 Sin[2.28056 S$PAR]+0.1 Sin[2.66842 S$PAR]] *)
```
```Mathematica
(* S$QUASIPERIODIC$HARMONICS$L2 is similar to S$QUASIPERIODIC$HARMONICS$L1 but uses quadratic minimization *)
FUN = First[S$FREQUENCY[SIG]] ;
SR4 = S$QUASIPERIODIC$HARMONICS$L2[
	20,                              (* -- max order of harmonics *)
	List[FUN],                       (* -- list of fundamental frequencies *)
	LinearModelFit,                  (* -- fit function *)
	SIG                              (* -- signal *)
] ;
(* Note that harmonics that do not present in the signal have small amplitudes *)
SR4["Harmonics"]
SR4["Harmonics"]//Chop//DeleteCases[List[_,List[0,0]]]
(* {-4.29049*10^-15,{0.212346,{1.34102*10^-12,1.}},{0.424692,{0.05,0.1}},{0.362963,{0.001,0.001}},{0.150617,{0.0005,0.0001}},{0.0617289,{1.7046*10^-14,-2.07928*10^-14}},{0.274075,{-3.61941*10^-14,-5.98041*10^-15}},{0.48642,{1.14854*10^-14,-4.44063*10^-15}},{0.301234,{-8.22035*10^-15,-2.08857*10^-15}},{0.088888,{5.66541*10^-15,-4.38919*10^-15}},{0.123458,{1.19066*10^-14,-1.42517*10^-15}},{0.335804,{2.32195*10^-15,5.29591*10^-15}},{0.451851,{1.76301*10^-14,-1.519*10^-14}},{0.239505,{-1.27258*10^-14,-6.35246*10^-15}},{0.0271591,{2.33274*10^-14,7.81487*10^-15}},{0.185187,{6.29069*10^-15,-1.63111*10^-14}},{0.397532,{-1.16272*10^-14,-5.1004*10^-14}},{0.390122,{-1.81475*10^-14,1.66029*10^-14}},{0.177776,{-1.61267*10^-14,3.47021*10^-14}},{0.0345697,{-3.44412*10^-14,-2.63957*10^-14}},{0.246916,{-4.99754*10^-15,2.19725*10^-15}}} *)
(* {0,{0.212346,{0,1.}},{0.424692,{0.05,0.1}},{0.362963,{0.001,0.001}},{0.150617,{0.0005,0.0001}}} *)
```
```Mathematica
(* Function S$PRONY[] *)
SR5 = S$PRONY[
	Take[SIG,500],   (* -- input signal *)
	2*4,             (* -- number of singular values to keep *)
	10.^-6           (* -- cut-off for real part of exponents *)
] ;
Last[SR5][t]
(* 0.0005 Cos[0.946354 t]+0.001 Cos[2.28056 t]+0.05 Cos[2.66842 t]+0.0001 Sin[0.946354 t]+1. Sin[1.33421 t]+0.001 Sin[2.28056 t]+0.1 Sin[2.66842 t] *)
```
```Mathematica
(* Function S$NAFF[] *)
(* Implementation of Laskar's NAFF (without orthogonalization and computation of frequency by S$FREQUENCY[1,<...>]) *)
(* <OUT> = S$NAFF[<NUM>,<SIG>,<LEV>] *)
(* <OUT> = {{<FRE_1>,<COM_1>},...} *)
(* <FRE_I> -- component frequency *)
(* <COM_I> -- component (function of time S$PAR) *)
SR6 = S$NAFF[    
	4,               (* -- # of components to search (integer) *)
	SIG,             (* -- input signal (real or comlex list with length equal to S$WINDOW$LENGTH) *)
	10.^-10          (* -- chop level (real) *)
] 
Subtract[Map[First,SR6],List[F1,F2,F3,F4]]
(* {{0.212346,Function[S$PAR,1. Sin[1.33421 S$PAR]]},{0.424692,Function[S$PAR,0.05 Cos[2.66842 S$PAR]+0.1 Sin[2.66842 S$PAR]]},{0.362963,Function[S$PAR,0.001 Cos[2.28056 S$PAR]+0.001 Sin[2.28056 S$PAR]]},{0.150617,Function[S$PAR,0.0005 Cos[0.946354 S$PAR]+0.0001 Sin[0.946354 S$PAR]]}} *)
(* {-1.11022*10^-16,2.22045*10^-16,-6.55032*10^-15,8.9373*10^-15} *)
```
```Mathematica
(* S$PRONY can be used for signals of the form: Exp[-a_i t](c_i Cos[2 Pi f_i t] + s_i Sin[2 Pi f_i t]) *)
(* S$QUASIPERIODIC$* functions can't be used for this form directry, but their low level components can *)
S$SET$VARIABLES[1,False,2,2048,8,12,2048,Automatic] ;
S$PROCESS

(* Define test  signal *)

(* Frequencies *)
F1 = N[EulerGamma/E] ;
F2 = 2F1 ;
F3 = 3F1 ;
F4 = 4F1 ;
List[F1,F2,F3,F4] = Abs[Mod[List[F1,F2,F3,F4],Times[2,S$RANGE],Times[Subtract[0,1],S$RANGE]]]

(* Amplitudes *)
A1 = List[1.0,0.0]       ;
A2 = List[0.1,0.05]      ;
A3 = List[0.001,0.001]   ;
A4 = List[0.0001,0.0005] ;

(* Exponents *)
E1 = - 0.001 ;
E2 = - 0.01 ;
E3 = - 0.05 ;
E4 = - 0.08 ;

SIG = Exp[E1 Range[S$WINDOW$LENGTH]] A1.List[Sin[2 Pi F1 Range[S$WINDOW$LENGTH]],Cos[2 Pi F1 Range[S$WINDOW$LENGTH]]] +
	  Exp[E2 Range[S$WINDOW$LENGTH]] A2.List[Sin[2 Pi F2 Range[S$WINDOW$LENGTH]],Cos[2 Pi F2 Range[S$WINDOW$LENGTH]]] +
	  Exp[E3 Range[S$WINDOW$LENGTH]] A3.List[Sin[2 Pi F3 Range[S$WINDOW$LENGTH]],Cos[2 Pi F3 Range[S$WINDOW$LENGTH]]] +
	  Exp[E4 Range[S$WINDOW$LENGTH]] A4.List[Sin[2 Pi F4 Range[S$WINDOW$LENGTH]],Cos[2 Pi F4 Range[S$WINDOW$LENGTH]]] ;
	  
(* Fourier amplitude spectra *)
SPE = S$SPECTRA[Times[S$WINDOW$DATA,S$PROCESS[SIG]]] ;

(* Plot signal and spectra *)
ListPlot[
	SIG,
	AspectRatio -> 1/2,
	PlotTheme -> "Detailed",
	ImageSize -> 600,
	PlotStyle -> Black,
	ImagePadding -> 20,
	PlotRange -> All
]
ListPlot[
	SPE,
	AspectRatio -> 1/2,
	PlotTheme -> "Detailed",
	ImageSize -> 600,
	PlotStyle -> Black,
	ImagePadding -> 20,
	PlotRange -> All
]
(* #1-Mean[#1]& *)
(* {0.212346,0.424692,0.362963,0.150617} *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/e02p3.png)
![](https://github.com/i-a-morozov/WIKI/blob/master/e02p4.png)
```Mathematica
(* Prony's method with dumping *)
RS1 = Last[S$PRONY[Take[SIG,500],2*4,10.^-6]][t]
(* E^(-0.08 t) (0.0005 Cos[0.946354 t]+0.0001 Sin[0.946354 t])+1. E^(-0.001 t) Sin[1.33421 t]+E^(-0.05 t) (0.001 Cos[2.28056 t]+0.001 Sin[2.28056 t])+E^(-0.01 t) (0.05 Cos[2.66842 t]+0.1 Sin[2.66842 t]) *)
```
```Mathematica
List[F1,F2,F3,F4]
(* Find frequencies *)
FRE = Map[Composition[First,Curry[S$FREQUENCY][SIG]],Range[4]]
(* Fit data for known frequencies *)
MOD = S$FIT$MODEL[
	FRE,
	SIG,
	Rule["Type",NonlinearModelFit],
	Rule["Damping",True]
] ;
RS2 = Last[MOD][t]
(* {0.212346,0.424692,0.362963,0.150617} *)
(* {0.212346,0.424692,0.362936,0.150108} *)
(* 5.70941*10^-9+E^(-0.0804957 t) (0.000504923 Cos[0.943154 t]+0.0000899674 Sin[0.943154 t])+E^(-0.001 t) (-3.42439*10^-8 Cos[1.33421 t]+1. Sin[1.33421 t])+E^(-0.0499815 t) (0.00100124 Cos[2.2804 t]+0.000997972 Sin[2.2804 t])+E^(-0.00999998 t) (0.0499998 Cos[2.66842 t]+0.0999999 Sin[2.66842 t]) *)
```
```Mathematica
(* Iterative procedure is not available for such signals from the get-go and accuracy for several frequencies can be low *)
```
```Mathematica
(* Iretative procedure (just rewrite with loop if needed), but it can easily fail *)
FRE = List[] ;
DAT = SIG ;

(* 1st iteration *)
FRE = AppendTo[FRE,First[S$FREQUENCY[DAT]]] 
MOD = S$FIT$MODEL[FRE,SIG,Rule["Type",NonlinearModelFit],Rule["Damping",True]] ;
DAT = Last[MOD]["FitResiduals"] ;

(* 2nd iteration *)
FRE = AppendTo[FRE,First[S$FREQUENCY[DAT]]] 
MOD = S$FIT$MODEL[FRE,SIG,Rule["Type",NonlinearModelFit],Rule["Damping",True]] ;
DAT = Last[MOD]["FitResiduals"] ;

Last[MOD][t]

(* Here 3rd iteration will be wrong, look at main peak frequency *)
First[S$FREQUENCY[DAT]]
(* But 'correct' peak *)
First[S$FREQUENCY[3,DAT]]

(* 3nd iteration *)
FRE = AppendTo[FRE,First[S$FREQUENCY[3,DAT]]] 
MOD = S$FIT$MODEL[FRE,SIG,Rule["Type",NonlinearModelFit],Rule["Damping",True]] ;
DAT = Last[MOD]["FitResiduals"] ;

(* 4th iteration *)
FRE = AppendTo[FRE,First[S$FREQUENCY[4,DAT]]] 
MOD = S$FIT$MODEL[FRE,SIG,Rule["Type",NonlinearModelFit],Rule["Damping",True]] ;
DAT = Last[MOD]["FitResiduals"] ;

RS3 = Last[MOD][t] ;
(* {0.212346} *)
(* {0.212346,0.424692} *)
(* -1.99832*10^-7+E^(-0.001 t) (-1.26721*10^-6 Cos[1.33421 t]+1. Sin[1.33421 t])+E^(-0.0100011 t) (0.0499179 Cos[2.66842 t]+0.100051 Sin[2.66842 t]) *)
(* 0.212183 *)
(* 0.362963 *)
(* {0.212346,0.424692,0.362963} *)
(* {0.212346,0.424692,0.362963,0.150616} *)
```
```Mathematica
(* Iterative procedure (with peak subtraction) gives better accuracy but should be used with care *)
RS1
RS2
RS3
(* E^(-0.08 t) (0.0005 Cos[0.946354 t]+0.0001 Sin[0.946354 t])+1. E^(-0.001 t) Sin[1.33421 t]+E^(-0.05 t) (0.001 Cos[2.28056 t]+0.001 Sin[2.28056 t])+E^(-0.01 t) (0.05 Cos[2.66842 t]+0.1 Sin[2.66842 t]) *)
(* 5.70941*10^-9+E^(-0.0804957 t) (0.000504923 Cos[0.943154 t]+0.0000899674 Sin[0.943154 t])+E^(-0.001 t) (-3.42439*10^-8 Cos[1.33421 t]+1. Sin[1.33421 t])+E^(-0.0499815 t) (0.00100124 Cos[2.2804 t]+0.000997972 Sin[2.2804 t])+E^(-0.00999998 t) (0.0499998 Cos[2.66842 t]+0.0999999 Sin[2.66842 t]) *)
(* 4.31039*10^-12+E^(-0.0799999 t) (0.000500002 Cos[0.94635 t]+0.0000999871 Sin[0.94635 t])+E^(-0.001 t) (-6.56003*10^-11 Cos[1.33421 t]+1. Sin[1.33421 t])+E^(-0.0499999 t) (0.000999994 Cos[2.28056 t]+0.001 Sin[2.28056 t])+E^(-0.01 t) (0.05 Cos[2.66842 t]+0.1 Sin[2.66842 t]) *)
```