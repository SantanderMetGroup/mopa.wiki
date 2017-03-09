### Data pre-processing

In this section we will consider the RSEP and TS methods for pseudo-absence data generation. See section [Pseudoa-bsence data generation](https://github.com/SantanderMetGroup/mopa/wiki/Pseudoabsence%20data%20generation), for a full worked example on generating pseudo-absences with `mopa`.

```r
data(biostack)
projection(biostack$baseline) <- CRS("+proj=longlat +init=epsg:4326")
r <- biostack$baseline$bio2
bg <- backgroundGrid(raster = r)

#RSEP pseudo-absences:
bg.profiled <- OCSVMprofiling(xy = Oak_phylo2, varstack = biostack$baseline, background = bg$xy)
RSEP_random <- pseudoAbsences(xy = Oak_phylo2, background = bg.profiled$absence, exclusion.buffer = 0.083*10, 

#TS pseudo-absences:
bg.extents <- bgRadio(xy = Oak_phylo2, background = bg$xy, start = 0.166, by = 0.083*10, unit = "decimal degrees")
TS_random <- pseudoAbsences(xy = Oak_phylo2, background = bg$xy, exclusion.buffer = 0.083*5, prevalence = -0.5, kmeans = FALSE)
```

### Model fitting

The `mopaFitting` function performs the species distribution modeling and the k-fold cross-validation for a set of presence/absence data per species. Algorithms supported are ”glm”, ”svm”, ”maxent”, ”mars”, ”randomForest”, ”cart.rpart” and ”cart.tree”. In the example below, we perform a 10-fold cross validation using the ”glm” modelling algorithm.

```r
fittingRSEP <- mopaFitting(y = RSEP_random, x = biostack$baseline, k = 10, algorithm = "glm")
```
If TS pseudo-absences are used, `mopaFitting` performs the species distribution modelling for each different background extent and fits obtained AUCs (corresponding to different background extents) to three non linear models (Michaelis-Menten, exponential2 and exponential3). The model that scores the lowest error is automatically selected to extract the Vm coefficient (equation 1 in the manuscript). Then, the minimum extent at which the AUC surpasses the Vm value is selected as the threshold extent (see Figure 3 in the manuscript), being the corresponding fitted SDM the one returned by `mopaFitting` and therefore the definitive to predict suitability probabilities in the study area. Besides, if argument `diagrams` is set to TRUE, A fitted model plot (as in Fig. 3 in Iturbide et al., 2015) is printed in the plotting environment:

```r
fittingTS <- mopaFitting(y = TS_random, x = biostack$baseline, k = 10, algorithm = "glm", diagrams = T)

```
![](http://meteo.unican.es/work/mopa/wiki/figs/aucextents.png)


For each modeled phylogeny the output list contains the following components: 

(1)model: fitted model with all data for training
(2)auc: AUC statistic in the cross validation
(3)kappa: kappa statistic in the cross validation 
(4)tss: true skill statistic in the cross validation
(5)fold.models: fitted model with partitioned data
(6)ObsPred: Observations and cross model prediction.

To extract a particular component for multiple phylogenies or species at once, function `extractFromModel` is applied. Next, we extract "model" for predicting later.

```r
modsTS <- extractFromModel(models = fittingTS, value = "model")
`````

### Prediction

To predict, function `mopaPredict` is used.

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

Function `nicheOver` computes niche overlap among rasters in a RasterStack, for example:

```r
no <- nicheOver(stack(unlist(list("TS" = prdTS, "RSEP" = prdRSEP))), metric = "D")
library(lattice)
levelplot(no, col.regions = rev(terrain.colors(16)))
```
![](http://meteo.unican.es/work/mopa/wiki/figs/no.png)

In the above image we see the level of overlap that exists between projected suitabilities considering both phylogenies and both pseudo-absence generation methods.