# Spatial phylogentic data

## Introduction

This vignette demonstrates the basic structure and creation of a spatial
phylogenetic data set, which is the first step of any analysis using
this R package. Spatial phylogenetic analyses require two essential
ingredients: data on the geographic distributions of a set of organisms,
and a phylogeny representing their evolutionary relationships. This
package stores these data as objects of class `'phylospatial'`.

The core idea of spatial phylogenetics is that analyses account for
every every single “lineage” on the phylogenetic tree, including
terminals and larger clades. Each lineage has a geographic range
comprising the collective ranges of all terminal(s) in the clade, and it
has a single branch segment whose length represents the evolutionary
history that is shared by those terminals and only those terminals. When
calculating biodiversity metrics, every lineage’s occurrence in a site
gets weighted by its branch length.

In this vignette, we’ll create a lightweight example of a `phylospatial`
object, look through its components to understand how it is structured,
and then demonstrate some more nuanced use cases with real data.
Finally, we’ll show how `phylospatial` objects can also be used for
traditional non-phylogenetic biodiversity data analyses, in cases when
incorporating a phylogeny is impossible or undesirable.

## A minimal example

Let’s begin by creating a simple `phylospatial` object. To do this, we
use the
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md)
function, which has two key arguments: `tree`, a phylogeny of class
`phylo`, and `comm`, a community data set representing the geographic
distributions of the terminal taxa (usually species). In the code below,
we simulate a random tree with five terminal taxa, and a raster data set
with 100 grid cells containing occurrence probabilities for each
terminal, with layer names corresponding to species on the tree. (A
differentiating feature of the `phylospatial` library is that it
supports quantitative data types like probabilities or abundances, in
addition to binary community data.) Then we pass them to
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md):

``` r

library(phylospatial); library(terra); library(ape); library(sf)

# simulate data
set.seed(1234)
n_taxa <- 5
x <- y <- 10
tree <- rtree(n_taxa)
comm <- rast(array((sin(seq(0, pi*12, length.out = n_taxa * x * y)) + 1)/2, 
                   dim = c(x, y, n_taxa)))
names(comm) <- tree$tip.label

# create phylospatial object
ps <- phylospatial(comm, tree)
ps
#> `phylospatial` object
#>   - 8 lineages across 100 occupied sites (100 total) 
#>   - community data type: probability 
#>   - branch length rescaling: sum1 
#>   - site weights: equal 
#>   - spatial data class: SpatRaster 
#>   - dissimilarity data: none
```

## Structure of a `phylospatial` object

#### Phylogeny

Our `phylospatial` object is a list with eight elements. Let’s look at
each of these in turn, starting with the `tree`. This is the phylogeny
we simulated, a tree of class `phylo` with 5 tips and 3 larger clades.
Note that the branch lengths of the input tree are scaled to sum to 1.
We can use
[`plot()`](https://rspatial.github.io/terra/reference/plot.html)
function to view the tree.

``` r

names(ps)
#>  [1] "comm"        "tree"        "spatial"     "occupied"    "n_sites"    
#>  [6] "site_weight" "data_type"   "clade_fun"   "rescale"     "dissim"

ps$tree
#> 
#> Phylogenetic tree with 5 tips and 4 internal nodes.
#> 
#> Tip labels:
#>   t5, t4, t3, t1, t2
#> 
#> Rooted; includes branch length(s).

plot(ps, "tree")
```

![](phylospatial-data_files/figure-html/tree-1.png)

#### Community matrix

The other key component is `comm`, which is a `matrix` containing
occurrence data. Although we supplied community data as a raster, it’s
stored here as a matrix, with a row for each *occupied* grid cell (i.e.,
cells where at least one taxon occurs) and a column for each taxon.
Unoccupied cells are excluded from the community matrix for performance;
their indices can be recovered from `ps$occupied`, which records which
rows in the original raster correspond to rows in `comm`. The total
number of sites including unoccupied cells is stored in `ps$n_sites`.
(For large datasets, the matrix can instead be stored in a sparse
format; see “Large data sets” below.) Let’s take a look at the matrix.
We can also `plot` the community data, which re-casts it as a spatial
data set (a raster, in this case).

``` r

head(ps$comm)
#>         clade1    clade2        t5         t4    clade3          t3         t1
#> [1,] 0.9980319 0.9889042 0.5000000 0.97780849 0.8226247 0.781536164 0.18807934
#> [2,] 0.9953701 0.9919546 0.8428239 0.94881279 0.4245239 0.421627315 0.00500815
#> [3,] 0.9997640 0.9997100 0.9991060 0.67560320 0.1861159 0.104363637 0.09127841
#> [4,] 0.9517871 0.9194606 0.8838080 0.30684210 0.4013750 0.002378797 0.39994761
#> [5,] 0.9172596 0.5786829 0.5596673 0.04318460 0.8036150 0.171166120 0.76305863
#> [6,] 0.9936764 0.2254502 0.2030598 0.02809548 0.9918358 0.518882839 0.98303074
#>              t2
#> [1,] 0.03467274
#> [2,] 0.28671168
#> [3,] 0.65480785
#> [4,] 0.93866795
#> [5,] 0.98383430
#> [6,] 0.76573040

plot(ps, "comm")
```

![](phylospatial-data_files/figure-html/comm-1.png)

We can see that in addition to our 5 terminal taxa, the data set also
includes geographic ranges for the 3 larger clades. Internally, the
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md)
function constructs ranges for every multi-tip clade on the tree, based
on the topology of the tree and the community data for the tips.

The specific way that these clade ranges are constructed depends on the
type of community data being used. The package supports three data
types: `"probability"`, `"abundance"`, and `"binary"`. Recall that our
data were probabilities; we could have specified that explicitly by
setting `data_type = "probability"` when we constructed our phylospatial
object, but the function detected this based on the values in our data
set, and we can confirm that it did so correctly by checking
`ps$data_type`. For probabilities, the default function used to
calculate clade occurrence values gives the probability that at least
one member of the clade is present in a given site. Abundance and binary
data have their own default functions. (You can also override the
defaults by supplying your own `clade_fun`—for example, if you had
occurrence probabilities that you knew were strongly non-independent
among species, you could specify `clade_fun = max`.) The function that
was used for a given data set can be accessed at `ps$clade_fun`.

Note that you can also specify your own clade ranges to
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md)
rather than letting it build them for you, by setting `build = FALSE`.
You might want to do this if, for example, you have modeled the
distributions of every clade in addition to every terminal species in
your data set.

#### Spatial data

The `spatial` component and relted metadata are the last key pieces of
our phylospatial object. (The only other element we haven’t mentioned
here is `dissim`, which is covered in the vignette on beta diversity.)
The spatial component of the object contains spatial reference data on
the geographic locations of the communities found in each row of the
community matrix.

In this example, the spatial data is a raster layer inherited from the
`SpatRaster` data we supplied as our `comm`. You can also supply vector
data (points, lines, or polygons) as an `sf` object. If the spatial data
is in raster, polygon, or line format, `phylospatial` will check whether
all features have equal area or length, and warn if they don’t. This
matters because taxon range sizes, which underlie endemism metrics and
spatial prioritization, treat every site as counting equally by default.
If your sites differ in size, the `site_weight` argument lets them count
unequally, for example in proportion to their area
(`site_weight = "area"`, using areas calculated by
[`ps_area()`](https://matthewkling.github.io/phylospatial/reference/ps_area.md)).
Because a taxon present in a large site may occupy only a small part of
it, there’s no single correct choice of weights; see the “Site weights”
section of
[`?phylospatial`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md)
for the trade-offs involved. Any weights are stored in `ps$site_weight`.

Two additional elements help manage the relationship between the
community matrix and the spatial data. `ps$occupied` is an integer
vector giving the row indices (in the original raster or data frame) of
the occupied sites stored in `comm`. `ps$n_sites` is the total number of
sites in the original data, including unoccupied cells. Functions that
return spatial results (like
[`ps_diversity()`](https://matthewkling.github.io/phylospatial/reference/ps_diversity.md))
automatically expand occupied-only results back to the full spatial
extent, inserting `NA` for unoccupied sites.

Also note that spatial data isn’t required; community data provided as a
matrix works just fine.

## Starting from occurrence points

If your data are occurrence point localities rather than a gridded
community data set—for example, records downloaded from GBIF or BIEN—you
can use
[`ps_grid()`](https://matthewkling.github.io/phylospatial/reference/ps_grid.md)
to rasterize them before building a `phylospatial` object. This function
takes a data frame of species occurrence records and produces a
`SpatRaster` with one layer per species, which can be passed directly to
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md).

``` r

# simulate occurrence records
set.seed(42)
occ <- data.frame(
  species = sample(tree$tip.label, 600, replace = TRUE),
  x = runif(600, 0, 10),
  y = runif(600, 0, 10)
)
 
# rasterize onto a grid (here we specify a resolution in the auto-generated CRS)
comm_grid <- ps_grid(occ, res = 50000)
comm_grid
#> class       : SpatRaster
#> size        : 23, 23, 5  (nrow, ncol, nlyr)
#> resolution  : 50000, 50000  (x, y)
#> extent      : -581580.4, 568419.6, -577702.5, 572297.5  (xmin, xmax, ymin, ymax)
#> coord. ref. : +proj=aea +lat_0=5.000684 +lon_0=5.003258 +lat_1=1.669384 +lat_2=8.331983 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs
#> source(s)   : memory
#> names       : t1, t2, t3, t4, t5
#> min values  :  0,  0,  0,  0,  0
#> max values  :  1,  1,  1,  1,  1
 
# build phylospatial object
ps_from_points <- phylospatial(comm_grid, tree)
ps_from_points
#> `phylospatial` object
#>   - 8 lineages across 369 occupied sites (529 total) 
#>   - community data type: binary 
#>   - branch length rescaling: sum1 
#>   - site weights: equal 
#>   - spatial data class: SpatRaster 
#>   - dissimilarity data: none
```

By default,
[`ps_grid()`](https://matthewkling.github.io/phylospatial/reference/ps_grid.md)
generates an Albers Equal Area grid centered on the data, so every cell
can count equally toward range sizes without the need for site weights.
If you have an existing grid you want to match (e.g., from environmental
raster layers), you can pass it as the `grid` argument. See
[`?ps_grid`](https://matthewkling.github.io/phylospatial/reference/ps_grid.md)
for details. Note that
[`ps_grid()`](https://matthewkling.github.io/phylospatial/reference/ps_grid.md)
handles only the spatial gridding step; coordinate cleaning (e.g.,
removing records in the ocean or with swapped lat/lon) and taxonomic
name matching should be done beforehand.

## A realistic example

Now let’s look at creating a phylospatial data set using real data. To
do this, we’ll use the example “moss” data set that ships with the
package, representing a phylogeny and modeled occurrence probabilities
for several hundred species of moss in California. The function
[`moss()`](https://matthewkling.github.io/phylospatial/reference/moss.md)
returns a pre-constructed `phylospatial` object based on these data, but
here let’s build one from scratch. In the code below we’ll load a raster
data set with a layer of occurrence probabilities for each species, and
a phylogeny representing their evolutionary relationships. We’ll then
pass these to
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md).

``` r

moss_comm <- rast(system.file("extdata", "moss_comm.tif", package = "phylospatial"))
moss_tree <- read.tree(system.file("extdata", "moss_tree.nex", package = "phylospatial"))
ps <- phylospatial(moss_comm, moss_tree)
plot(ps, "comm")
```

![](phylospatial-data_files/figure-html/moss-1.png)

``` r

plot(ps, "tree", type = "fan", show.tip.label = FALSE)
```

![](phylospatial-data_files/figure-html/moss-2.png)

## Large data sets

By default, the community matrix is stored as an ordinary dense matrix,
which holds a value for every combination of site and lineage. Since a
tree with *n* terminals has about 2*n* lineages, this can get large: a
data set with 30,000 species and a million grid cells would need about
500 GB of memory. In data sets like this, though, most taxa are absent
from most sites, and setting `sparse = TRUE` stores the community matrix
as a sparse matrix (a `dgCMatrix` from the `Matrix` package) that
records only the nonzero values. Clade ranges are then built directly in
sparse form, and `SpatRaster` inputs are read and converted a piece at a
time, so a dense copy of the full data set is never held in memory.
`comm` can also be supplied as a sparse matrix in the first place.

To see how this works, let’s convert the moss probabilities to
presence-absence data and build both dense and sparse versions of the
data set:

``` r

moss_binary <- moss_comm > 0.5
dense_ps <- phylospatial(moss_binary, moss_tree)
sparse_ps <- phylospatial(moss_binary, moss_tree, sparse = TRUE)
class(sparse_ps$comm)
#> [1] "dgCMatrix"
#> attr(,"package")
#> [1] "Matrix"

# fraction of values that are nonzero
Matrix::nnzero(sparse_ps$comm) / length(sparse_ps$comm)
#> [1] 0.1168569

# memory used by the community matrix
format(object.size(dense_ps$comm), units = "Kb")
#> [1] "1673.7 Kb"
format(object.size(sparse_ps$comm), units = "Kb")
#> [1] "345.3 Kb"
```

Only about 12% of the values are nonzero, so the sparse matrix is about
a fifth the size of the dense one. Sparse storage pays off only when
most values are zero, though: each stored value takes more memory than a
value in a dense matrix, so a sparse matrix is smaller only if fewer
than about two thirds of its values are nonzero, and computations are
faster only when the fraction is lower still. Keep in mind that clades
are more widespread than terminals, with deep clades occurring almost
everywhere, so a matrix including clades is denser than the terminal
data alone. Continuous data such as modeled occurrence probabilities are
often small but nonzero nearly everywhere; the original moss
probabilities are nonzero in about 90% of the community matrix, so
sparse storage wouldn’t help there.

A sparse data set gives the same results as a dense one. Some functions,
including
[`ps_diversity()`](https://matthewkling.github.io/phylospatial/reference/ps_diversity.md),
[`ps_prioritize()`](https://matthewkling.github.io/phylospatial/reference/ps_prioritize.md),
and
[`ps_prioritizr()`](https://matthewkling.github.io/phylospatial/reference/ps_prioritizr.md),
work with sparse data directly, while others, such as
[`ps_dissim()`](https://matthewkling.github.io/phylospatial/reference/ps_dissim.md)
and
[`ps_rand()`](https://matthewkling.github.io/phylospatial/reference/ps_rand.md),
convert the community matrix to a dense matrix internally. To prevent
these conversions from unexpectedly exhausting memory, they give an
error if the dense matrix would be larger than 2 GB. You can raise this
limit with `options(phylospatial.dense_limit = x)`, where `x` is a size
in GB. See the “Sparse data” section of
[`?phylospatial`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md)
for details.

``` r

all.equal(ps_diversity(dense_ps, spatial = FALSE), 
          ps_diversity(sparse_ps, spatial = FALSE))
#> [1] TRUE
```

## Non-phylogenetic data

While the `phylospatial` library is obviously designed for phylogenetic
analyses, it’s worth noting that it also supports non-phylogenetic
analyses. In cases where a phylogeny is unavailable or where a
traditional species-based biodiversity analysis is desired, you can
create a data set by calling
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md)
without providing a tree. All major functions in the package will still
work, and will assume that the taxa in `comm` are independent and
equally weighted.

In fact, traditional species-based methods can actually be considered a
specific case of more general phylogenetic methods, in which species are
assumed to be connected on a “star” phylogeny with a single polytomy and
equal branch lengths. In `phylospatial`, support for non-phylogenetic
data is implemented by creating a star phylogeny if no phylogeny is
provided by the user. Here’s how this looks for the simple community
data we created above:

``` r

ps <- phylospatial(comm)
plot(ps, "tree", type = "fan")
```

![](phylospatial-data_files/figure-html/species-1.png)

## Tree scaling

Branch lengths encode evolutionary information—divergence time,
molecular change, or another measure of evolutionary distance—and
different ways of transforming them before analysis can reveal different
facets of spatial phylogenetic structure. The `phylospatial` package
provides a family of tree-scaling functions for this purpose. See
[`?tree_scaling`](https://matthewkling.github.io/phylospatial/reference/tree_scaling.md)
for full documentation. These functions fall into two categories: affine
rescaling and differential transforms. All these tree scaling functions
return a `phylo` object with the same topology, so they can be passed
directly to
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md).

#### Affine rescaling

Affine rescaling applies a uniform multiplicative factor to every
branch, changing units without changing relative lengths or spatial
patterns.
[`rescale_tree()`](https://matthewkling.github.io/phylospatial/reference/tree_scaling.md)
provides three options, which are also available through the `rescale`
parameter of
[`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md):

- `"raw"` (no change)
- `"sum1"` (branch lengths sum to 1; this is the default for
  [`phylospatial()`](https://matthewkling.github.io/phylospatial/reference/phylospatial.md))
- `"tip1"` (longest root-to-tip path equals 1).

#### Differential transforms

Differential transforms change the shape of the branch-length
distribution, treating different branches differently based on their
position or length. These change what your diversity metrics are
measuring.

- [`uniform_tree()`](https://matthewkling.github.io/phylospatial/reference/tree_scaling.md)
  sets all branch lengths to 1, producing a cladogram. On a cladogram,
  PD reduces to clade richness, which represents the diversification or
  net speciation facet of macroevolution (Kling et al. 2019). Cladograms
  can be used in CANAPE-style analyses that compare PE on the original
  tree to PE on a cladogram to distinguish neo- from paleo-endemism
  (Mishler et al. 2014).
- [`slice_tree()`](https://matthewkling.github.io/phylospatial/reference/tree_scaling.md)
  retains only the portions of each branch that fall within a specified
  depth window, zeroing out the rest. This isolates evolutionary history
  attributable to a particular time range, enabling questions like
  “where is recently-evolved phylogenetic endemism concentrated?” The
  window can be defined on the tree itself or on a separate `reference`
  tree with the same topology (e.g., slicing a phylogram by a chronogram
  to isolate molecular divergence within a specific age range).
- [`delta_tree()`](https://matthewkling.github.io/phylospatial/reference/tree_scaling.md)
  applies Pagel’s (1999) delta transformation, a continuous alternative
  to slicing. It raises each node depth to the power `delta`,
  redistributing branch length along the depth axis while preserving
  total tree height. Values of `delta < 1` emphasize deeper divergence;
  `delta > 1` emphasizes recent divergence.

As an example, let’s rescale our tree to \[0, 1\] using `"tip1"`, then
slice it into deep and shallow halves and compare these to a cladogram:

``` r

moss_tree <- read.tree(system.file("extdata", "moss_tree.nex", package = "phylospatial"))
tree_01 <- rescale_tree(moss_tree, "tip1")
tree_deep <- slice_tree(tree_01, min = 0, max = 0.5, from = "root")
tree_shallow <- slice_tree(tree_01, min = 0, max = 0.5, from = "tips")
tree_clado <- uniform_tree(moss_tree)

par(mfrow = c(1, 4), mar = c(2, 1, 2, 1))
plot(moss_tree, show.tip.label = FALSE, main = "original")
plot(tree_shallow, show.tip.label = FALSE, main = "sliced (recent)")
plot(tree_deep, show.tip.label = FALSE, main = "sliced (ancient)")
plot(tree_clado, show.tip.label = FALSE, main = "cladogram")
```

![](phylospatial-data_files/figure-html/tree_scaling-1.png)
