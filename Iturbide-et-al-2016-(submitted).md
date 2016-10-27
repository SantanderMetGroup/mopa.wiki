In this tutorial we are using the same data used in other sections of the wiki, which is available with the `mopa` package and is of public domain. Despite not being the same data used for the experiment described in the manuscript, the methodological procedure is the same.

data(Oak_phylo2)
data(biostack)
```r
# Extract raster values at grid coordinates
ac <- xyFromCell(biostack$bio13, 1:ncell(biostack$bio13))
ex <- extract(biostack$bio13, ac)

# Convert to a Spatial object and define projection
sp_grid_world <- SpatialPoints(ac[-which(is.na(ex)), ])
projection(sp_grid_world) <- CRS("+proj=longlat +init=epsg:4326")
```

```r
bc <- rep(list(c(-10, 35, 30, 70)), times = length(Oak_phylo2))
del <- delimit(bounding.coords = bc, grid = sp_grid_world , names = names(Oak_phylo2))
bg <- del$bbs.grid
```

#TS method

```r
#step1
unsuitable.bg <-OCSVMprofiling(xy = Oak_phylo2,
                                     varstack = biostack,
                                     bbs.grid = bg)

#step2
ext <- bgRadio(xy = Oak_phylo2, bounding.coords = bc,
                     bg.absence = unsuitable.bg$absence,
                     start = 0.249, by = 0.249,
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
  modglmTS <- allModeling(data = presaus.TS[[i]], varstack = biostack,
                        
                        k = 10, algorithm = "mars", destdir = dirs[i],
                        
                        projection = CRS("+proj=longlat +init=epsg:4326"))

  modglmTS <- allModeling(data = presaus.TS[[i]], varstack = biostack,
                        
                        k = 10, algorithm = "glm", destdir = dirs[i],
                        
                        projection = CRS("+proj=longlat +init=epsg:4326"))

  modmxntTS <- allModeling(data = presaus.TS[[i]], varstack = biostack,
                        
                        k = 10, algorithm = "maxent", destdir = dirs[i],
                        
                        projection = CRS("+proj=longlat +init=epsg:4326"))
}
```



```r
auc_mars_TS <- list()
auc_glm_TS <- list()
auc_maxent_TS <- list()

for(i in 1:10){
  auc_mars_TS[[i]] <-loadTestValues(models = presaus.TS[[i]], test = "auc",sourcedir = dirs[i])
  auc_glm_TS[[i]] <-loadTestValues(models = presaus.TS[[i]], test = "auc",sourcedir = dirs[i])
  auc_maxent_TS[[i]] <-loadTestValues(models = modmxntTS, test = "auc", sourcedir = dirs[i])
  
}
```


```r
ind.mars.TS <- list()
ind.glm.TS <- list()
ind.maxent.TS <- list()

for(i in 1:10){
  # ind.phylo <- indextent(testmat = auc_multimodel, diagrams = TRUE)
  ind.mars.TS[[i]] <- indextent(testmat = auc_mars_TS[[i]], diagrams = TRUE)
  ind.glm.TS[[i]] <- indextent(testmat = auc_glm_TS[[i]], diagrams = TRUE)
  ind.maxent.TS[[i]] <- indextent(testmat = auc_maxent_TS[[i]], diagrams = TRUE)
}
```

#RS method

```r
bg.rs <- lapply(seq(along = bg), function(x){list("bg" = bg[[x]])})
names(bg.rs) <- names(bg)

```



```r
pa_RS <-list()
for (i in 1:10){
  pa_RS[[i]] <-PseudoAbsences(xy = Oak_phylo2, bg.grids = bg.rs,
                              exclusion.buffer = 0.249,
                              prevalence = 0.5, kmeans = FALSE)
}
```



```r
dirs.rs <- paste("mydirectory/modRS/round",1:10, sep="")
sapply(1:10, function(x){dir.create(dirs.rs[x])})

for(i in 1:10){
  modirs <- allModeling(data = presaus.RS[[i]], varstack = biostack,
                        
                        k = 10, algorithm = "mars", destdir = dirs.rs[i],
                        
                        projection = CRS("+proj=longlat +init=epsg:4326"))
  
  modirs <- allModeling(data = presaus.RS[[i]], varstack = biostack,
                        
                        k = 10, algorithm = "glm", destdir = dirs.rs[i],
                        
                        projection = CRS("+proj=longlat +init=epsg:4326"))
  
  modirs <- allModeling(data = presaus.RS[[i]], varstack = biostack,
                        
                        k = 10, algorithm = "maxent", destdir = dirs.rs[i],
                        
                        projection = CRS("+proj=longlat +init=epsg:4326"))
  
}
```

