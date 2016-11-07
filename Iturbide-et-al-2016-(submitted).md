In this tutorial we are using the same presence data used in other sections of this wiki, this is distributions of  phylogenies H11 and H5 in Europe. Regarding climatic variables, a subset of the data used in the manuscript is used  (E-OBS for the baseline data and the regional climate projection SMHI_ECHAM5 for the 2071-2100 period). This worked example is fully reproducible, as the data is available with the `mopa` package. 



```r
data(Oak_phylo2)
data(biostackENSEMBLES)
```

```r
# Extract raster values at grid coordinates
ac <- xyFromCell(biostackENSEMBLES$baseline$bio2, 1:ncell(biostackENSEMBLES$baseline$bio2))
ex <- extract(biostackENSEMBLES$baseline$bio2, ac)

# Convert to a Spatial object and define projection
sp_grid_world <- SpatialPoints(ac[-which(is.na(ex)), ])
projection(sp_grid_world) <- CRS("+proj=longlat +init=epsg:4326")

```

```r
del <- delimit(bounding.coords = c(-10, 35, 30, 70), grid = sp_grid_world)
bg <- del$bbs.grid
```

#TS method

```r
#step1
unsuitable.bg <-OCSVMprofiling(xy = presences,
                               varstack = biostackENSEMBLES$baseline,
                               bbs.grid = bg)

#step2
ext <- bgRadio(xy = presences, bounding.coords = c(-10, 35, 30, 70),
               bg.absence = unsuitable.bg$absence,
               start = 0.249, by = 0.249,
               unit = "decimal degrees")
```

```r
pa_TS <- list()
for (i in 1:10){
  pa_TS[[i]] <-PseudoAbsences(xy = presences, bg.grids = ext,
                              exclusion.buffer = 0.249,
                              prevalence = 0.5, kmeans = FALSE) 
}

presaus.TS <- list()
for(i in 1:10){
presaus.TS[[i]] <- bindPresAbs(presences = presences, absences = pa_TS[[i]])
}
```


```r
dirs <- paste("mydirectory/modTS/round",1:10, sep="")
sapply(1:10, function(x){dir.create(dirs[x])})
```

```r
for(i in 1:10){
  modmarsTS <- allModeling(data = presaus.TS[[i]], varstack = biostackENSEMBLES$baseline,
                          
                          k = 10, algorithm = "mars", destdir = dirs[i],
                          
                          projection = CRS("+proj=longlat +init=epsg:4326"))
  
  modglmTS <- allModeling(data = presaus.TS[[i]], varstack = biostackENSEMBLES$baseline,
                          
                          k = 10, algorithm = "glm", destdir = dirs[i],
                          
                          projection = CRS("+proj=longlat +init=epsg:4326"))
}
```



```r
auc_mars_TS <- list()
auc_glm_TS <- list()

for(i in 1:10){
  auc_mars_TS[[i]] <-loadTestValues(models = modmarsTS, test = "auc",sourcedir = dirs[i])
  auc_glm_TS[[i]] <-loadTestValues(models = modglmTS, test = "auc", sourcedir = dirs[i])
}
```


```r
ind.mars.TS <- list()
ind.glm.TS <- list()

for(i in 1:10){
  ind.mars.TS[[i]] <- indextent(testmat = auc_mars_TS[[i]], diagrams = TRUE)
  ind.glm.TS[[i]] <- indextent(testmat = auc_glm_TS[[i]], diagrams = TRUE)
}
```

```r
mars.models <- list()
glm.models <- list()

for(i in 1:10){
mars.models[[i]] <- loadDefinitiveModel(ind.mars.TS[[i]], slot = "allmod")
glm.models[[i]] <- loadDefinitiveModel(ind.glm.TS[[i]], slot = "allmod")
}
```

