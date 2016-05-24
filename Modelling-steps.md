## Data pre-processing

In Iturbide et al., 2015, we indicate the adequacy of using different ecotypes for modelling species distributions. Thus, functions in the mopa package are intended to deal with more than one group of presences simultaneously. In this
example, we use a list of 2 different Oak haplotypes (H11 and H5, see Table 1 in the manuscript), but the same steps may be followed in a joint analysis of multiple species. Of course, the most typical case (i.e., dealing with with a single group of species) can be also easily accomplished by providing a data.frame. The data set of species in this example is Oak_phylo2 and is provided with the mopa package. This is a modified subset of the Quercus sp Europe Petit 2002 database (Petit et al., 2002b), which is available in the Georeferenced Database of Genetic Diversity or (GD)2 . To aid in map representation, a dataset called wrld containing a World map is also included in the package.

```r
# Load map and Oak data
data(wrld)
data(Oak_phylo2)

# Map
plot(wrld, asp = 1, xlim= c(-10,50), ylim=c(40,60))
for (i in 1:length(Oak_phylo2)) {
        points(Oak_phylo2[[i]], pch = "*", cex = 0.5, col = colors()[i*50])
}

```

Predictor variables are typically stored in raster files. The different raster layers can be efficiently handled in R using the utilities of the raster package. mopa uses as input this type of raster objects. In particular, multiple layers can be arranged in a collection of RasterLayers objects called a RasterStack (see ?raster::raster for more information on raster objects).

```r
# RatserStack of environmental variables
data(biostack)
plot(biostack)
```

The regularly distributed grid points covering the continental area can be created with functions from the raster and sp packages as follows:

```r
# Extract raster values at grid coordinates
ac <- xyFromCell(biostack[[1]], 1:ncell(biostack[[1]]))
ex <- extract(biostack[[1]], ac)
# Convert to a Spatial object and define projection
sp_grid <- SpatialPoints(ac[-which(is.na(ex)), ])
projection(sp_grid) <- CRS("+proj=longlat +init=epsg:4326")
```
For ease of use, the previous steps can be skipped, as the sp_grid object is already included in the mopa package, covering the whole world at 10 km resolution.

```r
data(sp_grid)
```
Function `boundingCoords` creates a matrix of bounding coordinates around the known presence localities of the target species. In this case, since the Oak_phylo2 list contains two groups of points (one for each haplotype considered), a list of two matrices is created.

```r
oak.extension <- boundingCoords(xy = Oak_phylo2)
```

Function delimit creates a rectangular polygon shape from the bounding coordinates and does the intersection of the background points. A list with two objects is obtained: (1) bbs: polygon shape of the bounding boxes and (2)bbs.grid: a list of data frames of the background point grid limited by the bounding coordinates.

```r
box.grid <- delimit(bounding.coords = oak.extension, grid = sp_grid, names = names(Oak_phylo2))
# Plot presences and bounding boxes
plot(box.grid$bbs, asp = 1)
for (i in 1:length(Oak_phylo2)){
     points(Oak_phylo2[[i]], col = colors()[i*50])
}
```
 
##Three-step pseudo-absences generation

In this section we illustrate the steps followed to generate pseudo-absences following the RSEP, TS and TSKM procedures described in the manuscript.

###STEP1: environmental profiling

The first step is the selection of the environmentally unsuitable areas using a presence-only algorithm. In mopa this is done using a support vector machine based algorithm that performs a preliminary binary classification of the study
region (suitable/unsuitable) using as input the environmental conditions of the presence localities. This is done by function OCSVMprofiling which runs the one-class support vector machine algorithm (OCSVM) for each Oak group of the example:

```r
unsuitable.bg <-OCSVMprofiling(xy = Oak_phylo2, varstack = biostack, bbs.grid = box.grid$bbs.grid)
# Plot areas predicted as suitable (presence) and unsuitable
# (absence) for group H11
plot(unsuitable.bg$absence$H11, pch = "*", asp = 1)
points(unsuitable.bg$presence$H11, pch = "*", col = "pink2")
```
If the RSEP method (as described in Iturbide et al., 2015) is selected for pseudo-absence data generation, only the first step is needed, thus, at this point we can create random pseudo-absences in the unsuitable background and perform SDM. The same functions as in the TS and TSKM methods might be used for this purpose, these are PseudoAbsences and allModeling, which are detailed in the section below (STEP2).

```r
# Pseudo-absences are generated at random, in equal number to presences (prevalence) and keeping a 10 km distance to presences (exclusion buffer)
rsep_random <-PseudoAbsences(xy = Oak_phylo2, bg.grids = unsuitable.bg$absence, exclusion.buffer = 0.083, prevalence = 0.5, kmeans = FALSE)
# Bind presences and absences before modelling
presausRSEP <- list()
for (i in 1:length(Oak_phylo2)){
xyp <- cbind(Oak_phylo2[[i]], rep(1, nrow(Oak_phylo2[[i]])))
xya <- cbind(rsep_random[[i]], rep(0, nrow(rsep_random[[i]])))
```