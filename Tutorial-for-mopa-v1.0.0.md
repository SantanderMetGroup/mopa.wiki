


### Model Fitting and prediction


The `mopaFitting` function performs the species distribution modeling and the k-fold cross-validation for a set of presence/absence data per species, corresponding to different background extents. Algorithms supported are ”glm”, ”svm”, ”maxent”, ”mars”, ”randomForest”, ”cart.rpart” and ”cart.tree”. In the example below, we perform a 10-fold cross validation using the ”glm” modelling algorithm.

```r
fittingRSEP <- mopaFitting(y = RSEP_random, x = biostack$baseline, k = 10, algorithm = "glm")
```

In the third step, AUCs obtained and corresponding extents are fitted to three non linear models (Michaelis-Menten, exponential2 and exponential3). The model that scores the lowest error is automatically selected to extract the Vm coefficient (equation 1 in the manuscript). Then, the minimum extent at which the AUC surpasses the Vm value is selected as the threshold extent (see Figure 3 in the manuscript), being the corresponding fitted SDM the definitive to predict suitability probabilities in the study area.

We next indicate how to plot the results of the optimal spatial extent selection using the lattice package. First we load the data generated with the `allModeling` function and extract the corresponding AUC values. Function `loadTestValues` loads and stores AUC data in a matrix:

Model fitting is done by function `indextent`, that internally uses the `nls` function of R package `stats`. An index of the threshold extents is obtained. A fitted model plot (as in Fig. 3 in Iturbide et al., 2015) is also returned if
argument `diagrams` is set to `TRUE`.

```r
fittingTS <- mopaFitting(y = TS_random, x = biostack$baseline, k = 10, algorithm = "glm", diagrams = T)

```

For each modeled phylogeny the output list contains the following components: 

(1)model: fitted model with all data for training
(2)auc: AUC statistic in the cross validation
(3)kappa: kappa statistic in the cross validation 
(4)tss: true skill statistic in the cross validation
(5)fold.models: fitted model with partitioned data
(6)ObsPred: Observations and cross model prediction.

To extract a particular component for multiple phylogenies or species at once function `extractFromModel` is applied. Next, we extract "model" for predicting later.

```r
modsTS <- extractFromModel(models = fittingTS, value = "model")
`````
Once the optimal SDMs are chosen, we can generate the resulting suitability maps with function `mopaPredict`. 

Predictions for reference period:
```r
prdTS <- mopaPredict(models = modsTS, varstack = biostack$baseline)
spplot(stack(prdTS))
```
![](http://meteo.unican.es/work/mopa/wiki/figs/prdTS.png)

Predictions for future period:

```r
prdTS.fut <- mopaPredict(models = modsTS, varstack = biostack$future)
spplot(stack(prdTS.fut))
```

![](http://meteo.unican.es/work/mopa/wiki/figs/prdTS.fut.png)

### Combining funtions in `mopa` to the desired method for pseudo-absence data generation

We can combine functions in mopa to apply alternative methods of pseudo-absence data generation. Functions performing each step in RSEP, TS and TSKM are indicated in the conceptual diagram of the manuscript (Fig. 2). Functions involved in the TS and TSKM methods are:

`backgroundGrid + OCSVMprofiling + bgRadio + pseudoAbsences`

while the RSEP method only applies the first step of the Three-step methods, being the involved functions:

`backgroundGrid + OCSVMprofiling + pseudoAbsences`

If we want to establish a threshold distance of the background but are not interested in doing an environmental profiling of the background in the previous step, we can combine functions this way:

`backgroundGrid + bgRadio + pseudoAbsences`

If we want to apply the RS method (random sampling of the whole study domain) we just need to use:

`backgroundGrid + pseudoAbsences`

The rest of the functions for modeling and predicting (`backgroundGrid + pseudoAbsences`) are common to all pseudo-absence generation methods.

### Further options to asses model performace.

```r
modsTS <- extractFromModel(models = fittingTS, value = "ObsPred")
`````

