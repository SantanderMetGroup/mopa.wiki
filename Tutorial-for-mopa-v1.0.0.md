

###Generating pseudo-absences


In this section we illustrate the steps followed to generate pseudo-absences following the RSEP, TS and TSKM procedures described in Iturbide et al., 2015.

####RSEP: environmental profiling and pseudo-absence generation (2 steps)

The first step is the selection of the environmentally unsuitable areas using a presence-only algorithm. In mopa this is done using a support vector machine based algorithm that performs a preliminary binary classification of the study
region (suitable/unsuitable) using as input the environmental conditions of the presence localities. This is done by function `OCSVMprofiling` which runs the one-class support vector machine algorithm (OCSVM) for each Oak group of the example:

```r
bg.profiled <-OCSVMprofiling(xy = Oak_phylo2, varstack = biostack$baseline, background = bg$xy)

# Plot areas predicted as suitable (presence) and unsuitable
# (absence) for group H11
plot(bg.profiled$absence$H11, pch = "*", asp = 1, cex = 0.5)
points(bg.profiled$presence$H11, pch = "*", col = "pink2", cex = 0.5)
```
![](http://meteo.unican.es/work/mopa/wiki/figs/modellingsteps4.png)

If the RSEP method (as described in Iturbide et al., 2015) is selected for pseudo-absence data generation, only the first step is needed, thus, at this point we can create random pseudo-absences in the unsuitable background and perform SDM. The same functions as in the TS and TSKM methods are used for this purpose, these are `pseudoAbsences`, `mopaFitting`, `extractFromModel` and `mopaPredict` which are detailed in the following sections.

```r
# Pseudo-absences are generated at random, in equal number to presences (prevalence) and keeping a 10 km distance to presences (exclusion buffer)
RSEP_random  <- pseudoAbsences(xy = Oak_phylo2, background = bg.profiled$absence, exclusion.buffer = 0.083*10, prevalence = 0.5, kmeans = FALSE)

# Modelling
fittingRSEP <- mopaFitting(y = RSEP_random, x = biostack$baseline, k = 10, algorithm = "glm", threshold = NULL)
# Extract model class object
modsRSEP <- extractFromModel(models = fittingRSEP, value = "model")
# Predict
prdRSEP <- mopaPredict(models = modsRSEP, varstack = biostack$baseline)
```

####TS: environmental profiling + limit bakground to different extents + pseudo-absence generation (3 steps)

In the second step, SDMs are performed with pseudo-absences generated into different extents of the unsuitable background. Several functions are involved in this step. Function `bgRadio` performs the partition of the background space considering multiple distance thresholds. In other words, it creates backgrounds of different spatial extent for each species/population. In the example below, extents are created for a sequence of 10 km between distances, from 20 km to half the length of the diagonal of the bounding box, as described in Sec. 2.4 of the manuscript. A list of matrices containing xy coordinates is returned, each matrix corresponding to a different background extent tested.

```r
bg.extents <- bgRadio(xy = Oak_phylo2, background = bg.profiled$absence, start = 0.166, by = 0.083*10, unit = "decimal degrees")

# Plot presences for group H11 and background extents of 120, 520 and 1020 km
plot(bg.extents$H11$km1020, col = "green4", pch = "*", asp = 1)
points(bg.extents$H11$km520, pch = "*", col = "yellow")
points(bg.extents$H11$km120, pch = "*", col = "pink")
points(Oak_phylo2$H11, pch = ".", cex = 1.5)
```
![](http://meteo.unican.es/work/mopa/wiki/figs/bg.extents.png)

Function `PseudoAbsences` creates pseudo-absences either at random (TS method) or using the k-means clustering approach (TSKM method) for all the background extents considered. Prevalence (proportion of presences against pseudo-absences) and the exclusion buffer (minimum distance to be kept to presences without pseudo-absences) can also be set in this function using the arguments `prevalence` and `exclusion.buffer`.

In the example below, pseudo-absences are generated at random, in equal number to presences (prevalence) and keeping a 50 km distance to presences (exclusion buffer).

```r
TS_random <-pseudoAbsences(xy = Oak_phylo2, background = bg.extents, exclusion.buffer = 0.083*5, prevalence = -0.5, kmeans = FALSE)


# Plot presences/pseudo-absences for group H11 considering the background extent of 1020 km (green)
plot(bg.extents$H11$km2920, pch = "*", col = "grey", cex = .5, asp = 1)
points(bg.extents$H11$km1020, pch = 18, col = "green4", cex =.5)
points(TS_random$H11$km1020, col= "red", pch = ".", cex = 1.5)
points(Oak_phylo2$H11, col = "blue", pch = ".", cex = 1.5)
```
![](http://meteo.unican.es/work/mopa/wiki/figs/TS_random.png)

####TSKM: environmental profiling + limit baCkground to different extents + pseudo-absence generation with k-means clustering (3 steps)

In the example below, pseudo-absences are generated with k-means clustering, in equal number to presences (prevalence) and keeping a 10 km distance to presences (exclusion buffer).

```r
TSKM <-pseudoAbsences(xy = Oak_phylo2, background = bg.extents, exclusion.buffer = 0.083*5, prevalence = -0.5, kmeans = TRUE, varstack = biostack$baseline)

# Plot presences/pseudo-absences for group H11 considering the background extent of 120 km
plot(bg.extents$H11$km2920, pch="*", col= "grey", cex=.5, asp=1)
points(bg.extents$H11$km1020, pch=18, col= "green4", cex=.5)
points(TSKM$H11$km1020, col= "red", pch=".", cex=1.5)
points(Oak_phylo2$H11, col= "blue", pch=".", cex=1.5)
```
![](http://meteo.unican.es/work/mopa/wiki/figs/TSKM.png)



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

