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
S$SET$VARIABLES[                     (* -- re-initialization of basic variables and parameters *)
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
```
```Mathematica
```
```Mathematica
```
```Mathematica
```
```Mathematica
```
```Mathematica
```
```Mathematica
```
```Mathematica
```
```Mathematica
```
```Mathematica
```