### Data pre-processing

RSEP and TS. See section [Pseudoa-bsence data generation](https://github.com/SantanderMetGroup/mopa/wiki/Pseudoabsence%20data%20generation).

```r
data(biostack)
projection(biostack$baseline) <- CRS("+proj=longlat +init=epsg:4326")
r <- biostack$baseline$bio2
bg <- backgroundGrid(raster = r)
```

RSEP:
```r
bg.profiled <-OCSVMprofiling(xy = Oak_phylo2, varstack = biostack$baseline, background = bg$xy)
RSEP_random <- pseudoAbsences(xy = Oak_phylo2, background = bg.profiled$absence, exclusion.buffer = 0.083*10, 
```
TS:
```r
bg.extents <- bgRadio(xy = Oak_phylo2, background = bg$xy, start = 0.166, by = 0.083*10, unit = "decimal degrees")
TS_random <-pseudoAbsences(xy = Oak_phylo2, background = bg$xy, exclusion.buffer = 0.083*5, prevalence = -0.5, kmeans = FALSE)
```

### Model fitting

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

### Prediction

Once the optimal SDMs are chosen, we can generate the resulting suitability maps with function `mopaPredict`. 

Predictions for reference period:
```r
prdRSEP <- mopaPredict(models = modsRSEP, varstack = biostack$baseline)
prdTS <- mopaPredict(models = modsTS, varstack = biostack$baseline)
spplot(stack(prdTS))
```
![](http://meteo.unican.es/work/mopa/wiki/figs/prdTS.png)

Predictions for future period:

```r
prdRSEP.fut <- mopaPredict(models = modsRSEP, varstack = biostack$future)
prdTS.fut <- mopaPredict(models = modsTS, varstack = biostack$future)
spplot(stack(prdTS.fut))
```

![](http://meteo.unican.es/work/mopa/wiki/figs/prdTS.fut.png)


### Niche overlap

function `nicheOver`

```r
no <- nicheOver(stack(unlist(list("TS" = prdTS, "RSEP" = prdRSEP))), metric = "D")
library(lattice)
levelplot(no, col.regions = rev(terrain.colors(16)))
```
![](http://meteo.unican.es/work/mopa/wiki/figs/no.png)

