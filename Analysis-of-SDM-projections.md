***
UNDER CONSTRUCTION
***
<!--
In this section functions involved in the analysis of the outputs from `mopaPredict` are illustrated. The operations that produce the R objects used here are described in previous sections of this Wiki.

### Extract elements from the list returned by `mopaPredict`

```r

```
### Using functionalities from the `raster` and `sp` package

### Simple analysis of the variability in SDM projections


### Niche overlap

Function `nicheOver` computes niche overlap among rasters in a RasterStack, for example:

```r
no <- nicheOver(stack(unlist(list("TS" = prd.glmTS, "RSEP" = prd.glmRSEP))), metric = "D")
library(lattice)
levelplot(no, col.regions = rev(terrain.colors(16)))
```
![](http://meteo.unican.es/work/mopa/wiki/figs/no.png)

In the above image we see the level of overlap between projected suitabilities considering both phylogenies and both pseudo-absence generation methods.
-->