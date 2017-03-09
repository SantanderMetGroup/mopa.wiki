

We can combine functions in mopa to apply alternative methods of pseudo-absence data generation. Functions performing each step in RSEP, TS and TSKM are indicated in the conceptual diagram of the manuscript (Fig. 2). Functions involved in the TS and TSKM methods are:

`backgroundGrid + OCSVMprofiling + bgRadio + pseudoAbsences`

while the RSEP method only applies the first step of the Three-step methods, being the involved functions:

`backgroundGrid + OCSVMprofiling + pseudoAbsences`

If we want to establish a threshold distance of the background but are not interested in doing an environmental profiling of the background in the previous step, we can combine functions this way:

`backgroundGrid + bgRadio + pseudoAbsences`

If we want to apply the RS method (random sampling of the whole study domain) we just need to use:

`backgroundGrid + pseudoAbsences`

The rest of the functions for modeling and predicting (`backgroundGrid + pseudoAbsences`) are common to all pseudo-absence generation methods.


