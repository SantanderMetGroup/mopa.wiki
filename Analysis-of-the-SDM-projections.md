
### Niche overlap

Function `nicheOver` computes niche overlap among rasters in a RasterStack, for example:

```r
no <- nicheOver(stack(unlist(list("TS" = prdTS, "RSEP" = prdRSEP))), metric = "D")
library(lattice)
levelplot(no, col.regions = rev(terrain.colors(16)))
```
![](http://meteo.unican.es/work/mopa/wiki/figs/no.png)

In the above image we see the level of overlap that exists between projected suitabilities considering both phylogenies and both pseudo-absence generation methods.