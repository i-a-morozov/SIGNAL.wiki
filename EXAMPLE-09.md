# **Frequency correction**

```Mathematica
(* In this example frequency correction is performed based on: *)
(* J. Laskar, Frequency map analysis and quasiperiodic decompositions, 2003 *)
(* https://arxiv.org/abs/math/0305364 *)

(* From theorem 1 & 2 of the above reference, it follows that ones quasiperiodic decomposition is performed one can find corrections for frequencies *)
(* In fact, there is no need to use the result of these theorems directly *)
(* One can proceed as follows: *)
(* 1) Perform quasiperiodic decomposition for the given signal <sig> and obtain corresponding approximation <sig1> together with frequencies <fre1> *)
(* 2) For <sig2> perform another quasiperiodic decomposition and its corresponding approximation is <sig3> and frequencies <fre2> *)
(* 3) Corrected frequencies are <fre3> = 2 <fre1> - <fre2> *)
```
```Mathematica
(* Load SIGNAL code (SRC_SIGNAL) *)
Get[Environment["WM_SIGNAL"]]
```
```Mathematica
(* Define test signal *)
FRE = 0.123456 ;
LEN = 128 ;
SIG = 0.5 Cos[2 Pi FRE Range[LEN]] + 0.01 Cos[2 Pi 2 FRE Range[LEN]] + 0.005 Cos[2 Pi 3 FRE Range[LEN]] ;
```
```Mathematica
(* Re-initialization *)
S$SET$VARIABLES[1,False,2,LEN,8,12,LEN,Automatic] ;	  
```
```Mathematica
(* Set data for 1st decomposition *)
DAT = SIG ;
(* 1st decomposition *)
RS1 = S$QUASIPERIODIC$SUBTRACT[3,LinearModelFit,SIG] ;
FR1 = RS1["Frequencies"] ;
(* Set data for 2nd decomposition *)
DAT = RS1["Function"][Range[LEN]] ;
(* 2nd decomposition *)
RS2 = S$QUASIPERIODIC$SUBTRACT[3,LinearModelFit,DAT] ;
FR2 = RS2["Frequencies"] ;
(* Corrected frequencies *)
FR3 = Subtract[Times[2,FR1],FR2] ;
(* Check result *)
Subtract[FR1,Times[FRE,Range[3]]]
Subtract[FR3,Times[FRE,Range[3]]]

Last[S$FIT$MODEL[FR1,SIG]]["BestFitParameters"]
Last[S$FIT$MODEL[FR3,SIG]]["BestFitParameters"]
(* {5.76262*10^-10,-1.67208*10^-8,8.99312*10^-10} *)
(* {-2.69229*10^-15,5.27911*10^-14,2.66454*10^-15} *)
(* {-1.67391*10^-9,0.5,0.01,0.005,1.17314*10^-7,-6.80804*10^-8,1.82449*10^-9} *)
(* {7.91103*10^-15,0.5,0.01,0.005,-5.45804*10^-13,2.15608*10^-13,6.01559*10^-15} *)
```