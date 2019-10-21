# **Initialization**

```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *) 
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* SIGNAL functions, variables and parameters are documented and have templates available with CTRL+SHIFT+K (expand cell for a complete list) *)
(* Most functions in SRC_SIGNAL have comments *)
(* Expand cell for a complete list *)
TableForm[Map[Curry[Information]["Usage"],S$INFORMATION[]]]
```
```Mathematica
(* Once loaded functions, basic variables and parameters are defined *)
(* Re-initialization of basic variables and parameters can be done with S$SET$VARIABLES[] function *)
(* This will set variables to given input values and recompute parameters (frequency range and window data) *)
(* These variables are used by quasiperiodic decomposition and FMA related functions *)
S$SET$VARIABLES[                         (* -- re-initialization of basic variables and parameters *)
	1,                               (* -- signal sampling rate (integer) *)
	False,                           (* -- complex input signal flag (true or false) *)
	1,                               (* -- cosine window order (positive integer or real) *)
	1024,                            (* -- window length (integer) *)
	8,                               (* -- refined spectra interpolation order (integer) *)
	12,                              (* -- number of points to use in spectra interpolation (integer) *)
	1024,                            (* -- number of (randomly selected) points to use for signal fitting (integer) *)
	Automatic                        (* -- fitting method (valid method for LinearModelFit[], GeneralizedLinearModelFit[] or NonlinearModelFit[]) *) 
] ;
```
```Mathematica
(* Global basic variables and parameters can be printed by S$PRINT$VARIABLES[] or with option "Verbose" in S$SET$VARIABLES[] *)
S$PRINT$VARIABLES[]                 (* -- print global variables, parametes and plot window data *)
```
![](https://github.com/i-a-morozov/WIKI/blob/master/s_e00_p01.png)
```Mathematica
(* S$PROCESS[] function is not re-initialized by S$SET$VARIABLES[], but it can be changed manualy *)
(* This function is applied to the input signal before the application of window *)
(* Some examples of possible choices for S$PROCESS[] function: *)
(* Function[Subtract[Slot[1],Mean[Slot[1]]]]   -- subtract mean value *)
(* Function[Subtract[Slot[1],Median[Slot[1]]]] -- subtract median value *)
(* Standardize                                 -- standardize input signal *) 
(* Note: this function is applied to full input signal irrespective of selected window length *)
(* Filter can be added to S$PROCESS[] function, e.g.  Composition[...,Standardize] *)
(* Zeros (if used) should be padded after application of window function *)
S$PROCESS = Function[Subtract[Slot[1],Mean[Slot[1]]]] 
(* #1-Mean[#1]& *)
```
```Mathematica
(* Better S$PROCESS function can be defined using S$MEAN (not default) *)
S$PROCESS = Function[Subtract[Slot[1],S$MEAN[Slot[1]]]] 
(* #1-S$MEAN[#1]& *)
```
```Mathematica
(* Even better S$PROCESS function is S$WEIGHTED$MEAN (default) *) 
S$PROCESS = Function[Subtract[Slot[1],S$WEIGHTED$MEAN[Slot[1]]]] 
(* #1-S$WEIGHTED$MEAN[#1]& *)
```
```Mathematica
(* Definition of signal harmonics: *)
(* REAL    :  h_i = a_i Cos[2 Pi f_i] + b_i Sin[2 Pi f_i] (real signal) *)
(* COMPLEX :  h_i = (a_i + I b_i) Exp[- 2 Pi I f_i] (complex signal)      *)
(* Note, changing default values of FourierParameters might lead to unexpected results, since fourier parammeters for refined spectra assume {1,-1} initial fourier parameters *)
```
```Mathematica
(* Test (real)  *)
(* s = h_1 + h_2 + ... *)
(* h_i = a_i Cos[2 Pi f_i] + b_i Sin[2 Pi f_i] *)
(* Set parameters *)
S$SET$VARIABLES[1,False,4,4096,8,12,512,Automatic] ;
(* Define signal (frequencies and amplitudes) *)
F1 = 0.123456789 ; A1 = 1.00000 ; B1 = 0.1000 ;
F2 = 0.234567890 ; A2 = 0.10000 ; B2 = 0.0500 ;
F3 = 0.345678901 ; A3 = 0.00100 ; B3 = 0.0005 ;
F4 = 0.456789012 ; A4 = 0.00001 ; B4 = 0.0001 ;
SIG = Range[S$WINDOW$LENGTH] ;
SIG = A1 Cos[2 Pi F1 SIG] + B1 Sin[2 Pi F1 SIG] +
      A2 Cos[2 Pi F2 SIG] + B2 Sin[2 Pi F2 SIG] +
      A3 Cos[2 Pi F3 SIG] + B3 Sin[2 Pi F3 SIG] +
      A4 Cos[2 Pi F4 SIG] + B4 Sin[2 Pi F4 SIG] ;
(* Reconstruct signal from data *)      
RES = S$NAFF[4,SIG,10.^-10] ;
(* Results *)
NumberForm[TableForm[Map[First,RES]],10]
TableForm[Collect[Through[Map[Last,RES][T]],List[Cos[__],Sin[__]]]]
(* 0.123456789 *)
(* 0.23456789 *)
(* 0.345678901 *)
(* 0.456789012 *)

(* 1. Cos[0.775702 T]+0.1 Sin[0.775702 T] *)
(* 0.1 Cos[1.47383 T]+0.05 Sin[1.47383 T] *)
(* 0.001 Cos[2.17196 T]+0.0005 Sin[2.17196 T] *)
(* 0.00001 Cos[2.87009 T]+0.0001 Sin[2.87009 T] *)
```
```Mathematica
(* Test (complex) *)
(* s = h_1 + h_2 + ... *)
(* h_i = (a_i + I b_i) Exp[- 2 Pi f_i] = (a_i + I b_i) Cos[2 Pi f_i] + (b_i - I a_i) Sin[2 Pi f_i] *)
(* Set parameters *)
S$SET$VARIABLES[1,True,4,4096,8,12,512,Automatic] ;
(* Define signal (frequencies and amplitudes) *)
F1 = 0.123456789 ; A1 = 1.00000 ; B1 = 0.1000 ;
F2 = 0.234567890 ; A2 = 0.10000 ; B2 = 0.0500 ;
F3 = 0.345678901 ; A3 = 0.00100 ; B3 = 0.0005 ;
F4 = 0.456789012 ; A4 = 0.00001 ; B4 = 0.0001 ;
SIG = Range[S$WINDOW$LENGTH] ;
SIG = Range[S$WINDOW$LENGTH] ;
SIG = (A1 + I B1) Cos[2 Pi F1 SIG] - I (A1 + I B1) Sin[2 Pi F1 SIG] +
      (A2 + I B2) Cos[2 Pi F2 SIG] - I (A2 + I B2) Sin[2 Pi F2 SIG] +
      (A3 + I B3) Cos[2 Pi F3 SIG] - I (A3 + I B3) Sin[2 Pi F3 SIG] +
      (A4 + I B4) Cos[2 Pi F4 SIG] - I (A4 + I B4) Sin[2 Pi F4 SIG] ;
(* Reconstruct signal from data *)  
RES = S$NAFF[4,SIG,10.^-10] ;
(* Results *)
NumberForm[TableForm[Map[First,RES]],10]
TableForm[Collect[Through[Map[Last,RES][T]],List[Cos[__],Sin[__]]]]
(* 0.123456789 *)
(* 0.23456789 *)
(* 0.345678901 *)
(* 0.456789012 *)

(* (1. +0.1 I) Cos[0.775702 T]+(0.1 -1. I) Sin[0.775702 T] *)
(* (0.1 +0.05 I) Cos[1.47383 T]+(0.05 -0.1 I) Sin[1.47383 T] *)
(* (0.001 +0.0005 I) Cos[2.17196 T]+(0.0005 -0.001 I) Sin[2.17196 T] *)
(* (0.00001 +0.0001 I) Cos[2.87009 T]+(0.0001 -0.00001 I) Sin[2.87009 T] *)
```
```Mathematica
(* Test (complex) *)
(* s = h_1 + h_2 + ... *)
(* h_i = (a_i + I b_i) Exp[- 2 Pi f_i] = (a_i + I b_i) Cos[2 Pi f_i] + (b_i - I a_i) Sin[2 Pi f_i] *)
S$SET$VARIABLES[1,True,4,4096,8,12,512,Automatic] ;
(* Define signal (frequencies and amplitudes) *)
F1 = 0.123456789+0.5 ; A1 = 1.00000 ; B1 = 0.1000 ;
F2 = 0.234567890+0.5 ; A2 = 0.10000 ; B2 = 0.0500 ;
F3 = 0.345678901+0.5 ; A3 = 0.00100 ; B3 = 0.0005 ;
F4 = 0.456789012+0.5 ; A4 = 0.00001 ; B4 = 0.0001 ;
SIG = Range[S$WINDOW$LENGTH] ;
SIG = Range[S$WINDOW$LENGTH] ;
SIG = (A1 + I B1) Cos[2 Pi F1 SIG] - I (A1 + I B1) Sin[2 Pi F1 SIG] +
      (A2 + I B2) Cos[2 Pi F2 SIG] - I (A2 + I B2) Sin[2 Pi F2 SIG] +
      (A3 + I B3) Cos[2 Pi F3 SIG] - I (A3 + I B3) Sin[2 Pi F3 SIG] +
      (A4 + I B4) Cos[2 Pi F4 SIG] - I (A4 + I B4) Sin[2 Pi F4 SIG] ;
(* Reconstruct signal from data *)  
RES = S$NAFF[4,SIG,10.^-10] ;
(* Results *)
NumberForm[TableForm[Map[First,RES]],10]
TableForm[Collect[Through[Map[Last,RES][T]],List[Cos[__],Sin[__]]]]
(* 0.623456789 *)
(* 0.73456789 *)
(* 0.845678901 *)
(* 0.956789012 *)

(* (1. +0.1 I) Cos[3.91729 T]+(0.1 -1. I) Sin[3.91729 T] *)
(* (0.1 +0.05 I) Cos[4.61543 T]+(0.05 -0.1 I) Sin[4.61543 T] *)
(* (0.001 +0.0005 I) Cos[5.31356 T]+(0.0005 -0.001 I) Sin[5.31356 T] *)
(* (0.00001+0.0001 I) Cos[6.01168 T]+(0.0001 -0.00001 I) Sin[6.01168 T] *)
```