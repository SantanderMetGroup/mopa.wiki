In this tutorial we are using the same data used in other sections of the wiki, which is available with the `mopa` package and is of public domain. Despite not being the same data used for the experiment described in the manuscript, the methodological procedure is the same.

```r
data(Oak_phylo2)
presences <- Oak_phylo2$H11
data(biostack)
```

```r
# Extract raster values at grid coordinates
ac <- xyFromCell(biostack$bio13, 1:ncell(biostack$bio13))
ex <- extract(biostack$bio13, ac)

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
                               varstack = biostack,
                               bbs.grid = bg)

#step2
ext <- bgRadio(xy = presences, bounding.coords = c(-10, 35, 30, 70),
               bg.absence = unsuitable.bg$absence,
               start = 0.083, by = 0.083,
               unit = "decimal degrees")
```

```r
pa_TS <- list()
for (i in 1:10){
  pa_TS[[i]] <-PseudoAbsences(xy = Oak_phylo2, bg.grids = ext,
                              exclusion.buffer = 0.249,
                              prevalence = 0.5, kmeans = FALSE) 
}
```


```r
dirs <- paste("mydirectory/modTS/round",1:10, sep="")
sapply(1:10, function(x){dir.create(dirs[x])})
```

```r
for(i in 1:10){
  modmarsTS <- allModeling(data = presaus.TS[[i]], varstack = biostack,
                          
                          k = 10, algorithm = "mars", destdir = dirs[i],
                          
                          projection = CRS("+proj=longlat +init=epsg:4326"))
  
  modglmTS <- allModeling(data = presaus.TS[[i]], varstack = biostack,
                          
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

