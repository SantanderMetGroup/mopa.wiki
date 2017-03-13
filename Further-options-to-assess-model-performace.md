
Function `extractFromModel` extracts the desired element from a list returned by function `mopaTrain` (see previous section). Extracting "ObsPred" we obtain matrixes with observed (0 or 1) and predicted (from 0 to 1) values, allowing further assessment of model accuracy by functionalities of other packages.
```r
modsTS <- extractFromModel(models = glmTS, value = "ObsPred")
`````

***
[go to next section -->](https://github.com/SantanderMetGroup/mopa/wiki/Analysis-of-SDM-projections)
***