

In this section we illustrate the steps followed to generate pseudo-absences following the RSEP, TS and TSKM procedures described in Iturbide et al., 2015.

###RSEP: environmental profiling and pseudo-absence generation (2 steps)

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

###TS: environmental profiling + limit bakground to different extents + pseudo-absence generation (3 steps)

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

###TSKM: environmental profiling + limit baCkground to different extents + pseudo-absence generation with k-means clustering (3 steps)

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

