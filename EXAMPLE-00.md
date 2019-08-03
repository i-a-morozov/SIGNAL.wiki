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
(* output omitted *)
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
![](https://github.com/i-a-morozov/WIKI/blob/master/e00p1.png)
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
(* #1 - Mean[#1] & *)
```
```Mathematica
(* Better S$PROCESS function can be defined using S$MEAN (not default) *)
S$PROCESS = Function[Subtract[Slot[1],S$MEAN[Slot[1]]]] 
(* #1 - S$MEAN[#1] & *)
```
```Mathematica
(* Even better S$PROCESS function is S$WEIGHTED$MEAN (not default) *) 
S$PROCESS = Function[Subtract[Slot[1],S$WEIGHTED$MEAN[Slot[1]]]] 
#1-S$WEIGHTED$MEAN[#1]&
```