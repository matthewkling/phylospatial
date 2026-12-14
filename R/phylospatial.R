# instantiate a new `phylospatial` object
new_phylospatial <- function(comm, tree, spatial, occupied, n_sites,
                             dissim = NULL, data_type, clade_fun, rescale,
                             site_weight = NULL){
      stopifnot(inherits(tree, "phylo"))
      stopifnot(is.character(data_type))
      structure(list(comm = comm,
                     tree = tree,
                     spatial = spatial,
                     occupied = occupied,
                     n_sites = n_sites,
                     site_weight = site_weight,
                     data_type = data_type,
                     clade_fun = clade_fun,
                     rescale = rescale,
                     dissim = NULL),
                class = "phylospatial")
}


#' Create a spatial phylogenetic object
#'
#' This function creates a \code{phylospatial} object. This is the core data type in the phylospatial library, and
#' is a required input to most other functions in the package. The two essential components of a spatial phylogenetic object
#' are a phylogenetic tree and an community data set.
#'
#' @param comm Community data representing the distribution of terminal taxa across sites. Can be a matrix with a column per terminal and
#' a row per site (either a base R matrix or a sparse matrix from the `Matrix` package), a \link[terra]{SpatRaster} with one layer per
#' terminal, or a `sf` data with a column per terminal. Taxa whose names do
#' not match between column/layer names in \code{comm} and tip labels in \code{tree} will be dropped with a warning (unless `build = FALSE`).
#' @param tree Phylogeny of class \link[ape]{phylo}. Terminals whose names do not match \code{comm} will be dropped with a warning (unless
#' `build = FALSE`). If this argument is not provided, terminals are assumed to follow a "star" tree with uniform branch lengths, which
#' will lead to non-phylogenetic versions of any analyses done with the resulting `phylospatial` object. Must be a rooted tree.
#' @param spatial An optional `SpatRaster` layer or `sf` object indicating site locations. The number of cells or rows must match \code{comm}.
#' Ignored if \code{comm} is a `SpatRaster` or `sf` object.
#' @param data_type Character giving the data type of \code{comm}. Must be "binary", "probability", "abundance", "auto" (the default), or "other".
#' This determines how community values for clades are calculated from the values for terminal taxa. If "binary" (presence-absence),
#' a clade is considered present in a site if any terminal in the clade is present. If "probability," clade probabilities are calculated
#' as the probability that at least one terminal is present in a site. If "abundance," clade abundances are calculated as the sum of
#' abundances for terminals in the clade in a site. If "auto," an attempt is made to guess which of these three data types was provided.
#' If `clade_fun` is provided, it is used to calculate clade values instead, but `data_type` is still used to validate the data
#' and to determine which methods are available in other functions (e.g. the null models in [ps_rand()]). This argument is ignored
#' if `build = FALSE`. If "other", a custom `clade_fun` must be supplied.
#' @param clade_fun Function to calculate the local community weight for a clade based on community weights for tips found in a given location.
#' Must be either NULL (the default, in which case the default function for the selected `data_type` is used) or a summary function that
#' takes a numeric vector and returns a single numeric output. A custom function is applied to the values of all terminals in each
#' clade, which is slower than the built-in calculations for large phylogenies. Ignored if \code{comm} already includes clade ranges.
#' @param build Logical indicating whether \code{comm} already includes clade ranges that should be used instead of building new ones.
#'    Default is `TRUE`. If `FALSE`, `clade_fun` is ignored, no checks are performed to harmonize the tip labels and the community data, and
#'    the columns of \code{comm} must exactly match the order of `tree` edges including tips and larger clades. If clade ranges are included in
#'    `comm` but `build = TRUE`, they will be dropped and new clade ranges will be built.
#' @param check Logical indicating whether community data should be validated. Default is TRUE.
#' @param area_tol Numeric value giving tolerance for variation in the area of sites. Default is `0.01`. If `site_weight` is `NULL` and the
#'    coefficient of variation in the area or length of occupied spatial units (e.g. grid cells) exceeds this value, a warning is issued,
#'    since sites will be weighted equally in calculating range sizes even though they differ in size. This argument is ignored if
#'    `site_weight` is provided, if `check = FALSE`, or if no spatial data is provided.
#' @param rescale Character giving the branch-length rescaling method applied
#'    to the tree during construction. Must be `"sum1"` (default), `"tip1"`, or `"raw"`.
#'    `"sum1"` divides all branch lengths so they sum to 1. `"tip1"` divides all branch
#'    lengths by the longest root-to-tip path. `"raw"` applies no rescaling, preserving
#'    the original branch-length units. See [rescale_tree()] for details. Note that
#'    rescaling does not affect spatial patterns or statistical significance of diversity
#'    metrics---only their numeric scale.
#' @param sparse Logical indicating whether to store the community matrix as a sparse matrix (`TRUE`) or a dense matrix (`FALSE`,
#'    the default). See the "Sparse data" section below.
#' @param site_weight Optional weights determining how much each site contributes to the range sizes of the taxa that occur there.
#'    Can be `NULL` (the default), in which case all sites are weighted equally; `"area"`, in which case sites are weighted by their
#'    area (or length, for lines) as calculated by [ps_area()]; or a numeric vector, single-layer `SpatRaster`, or `sf` object with one
#'    value per site (including unoccupied sites). Values must be positive for occupied sites, and are rescaled to have a mean of 1
#'    across occupied sites. See the "Site weights" section below.
#'
#' @details
#' This function formats the input data as a `phylospatial` object. Beyond validating, cleaning, and restructing the data, the main operation
#' it performs is to compute community occurrence data for every internal clade on the tree.
#'
#' Unoccupied sites (rows where no taxon occurs) are automatically removed from the community matrix during construction to improve
#' performance. The original site indices of occupied rows are stored in `ps$occupied`, and the total number of sites (including
#' unoccupied) in `ps$n_sites`, enabling reconstruction of full-extent spatial outputs. Functions that return spatial results
#' automatically expand occupied-only data back to the full spatial extent.
#'
#' If your data are in the form of occurrence point localities (e.g. from GBIF or BIEN) rather
#' than a gridded community data set, use [ps_grid()] to rasterize the points onto a spatial grid
#' before passing the result to this function.
#'
#' @section Sparse data:
#' For large data sets in which most taxa are absent from most sites, setting `sparse = TRUE` stores the community matrix as a sparse
#' `dgCMatrix` from the `Matrix` package, which records only the nonzero values. This can use much less memory and make
#' construction and some analyses much faster. Any type of `comm` input can be used: sparse inputs are used directly, dense matrices
#' and `sf` data are converted, and `SpatRaster` data are read and converted a layer at a time (or in blocks of rows, for files
#' containing multiple layers), so that a dense copy of the full data set is never held in memory. With `sparse = FALSE`, sparse
#' inputs are converted to dense matrices. Custom `clade_fun`s cannot currently be used with sparse data.
#'
#' Sparse matrices cannot contain `NA` values, so `NA`s in `comm` are treated as zeros (absences) when `sparse = TRUE`. This
#' gives the same results as dense storage when `NA`s mark sites where no taxa have data, such as cells outside the study
#' area, since these sites are excluded either way. But results can differ for sites that have `NA`s for some taxa and values
#' for others: dense storage keeps these `NA`s, which carry over to the clades containing those taxa and to phylogenetic
#' metrics such as PD for those sites, while sparse storage treats them as absences. To get identical results with both, replace
#' such `NA`s before constructing the data set.
#'
#' Sparse data are supported directly by [ps_diversity()] (except for the `"ShPD"`, `"ShPE"`, `"SiPD"`, `"SiPE"`, `"MPDT"`,
#' `"MPDN"`, `"VPDT"`, and `"VPDN"` metrics), [ps_prioritize()], [ps_prioritizr()] with `spatial = FALSE`, [ps_performance()],
#' and [ps_get_comm()] with `spatial = FALSE`. Other functions, and options that return spatial layers for every taxon, convert the
#' community matrix to a dense matrix. To avoid unexpectedly exhausting memory, these conversions give an error if the dense matrix
#' would be larger than a size limit, which is 2 GB by default and can be changed with `options(phylospatial.dense_limit = x)`,
#' where `x` is a size in GB.
#'
#' @section Site weights:
#' A taxon's range size underlies endemism metrics and spatial prioritization: the endemism a taxon contributes to a site, and
#' the value of protecting that site, both depend on the share of the taxon's range found there. By default, every site counts
#' equally toward range size, so the range size of a taxon is the number of sites it occupies (or its total probability or
#' abundance across sites). This is appropriate for equal-area grid cells, but not necessarily when sites differ in size, as with
#' polygons of varying size or grid cells in a longitude/latitude coordinate system.
#'
#' The `site_weight` argument controls how much each site counts. Weighting by area treats range size as the total area of the
#' sites a taxon occupies. This is exact if community values represent the fraction of each site occupied by a taxon. But for
#' presence data, it assumes that a taxon present in a site occupies all of it, overstating the range sizes of taxa found in large
#' sites. Equal weights err in the opposite direction, counting presence in a large site no more than presence in a small one.
#' Neither is correct in general. An intermediate option is to use weights of `ps_area(x)^z` with `0 < z < 1`, reflecting the
#' tendency of taxa to occupy a declining fraction of a site as site size increases. Because the appropriate value of `z` is
#' generally unknown and varies among taxa, it can be useful to compare results across a range of values.
#'
#' Site weights affect functions and metrics that depend on range size: the endemism metrics in [ps_diversity()], [ps_rand()], and
#' [ps_canape()]; the `endemism` option of [ps_dissim()] and [ps_regions()]; and [ps_prioritize()], [ps_prioritizr()], and
#' [ps_performance()]. They do not affect metrics that don't involve range size, such as PD. [ps_canaper()] does not support
#' site weights.
#'
#' @return A `phylospatial` object, which is a list containing the following elements:
#' \describe{
#'  \item{"data_type":}{ Character indicating the community data type}
#'  \item{"tree":}{ Phylogeny of class `phylo`}
#'  \item{"comm":}{ Community matrix containing only occupied sites, including a column for every terminal taxon
#'     and every larger clade. Column order corresponds to tree edge order. This is a sparse `dgCMatrix` if `sparse = TRUE`.}
#'  \item{"spatial":}{ A `SpatRaster` or `sf` providing spatial coordinates for all sites (including unoccupied).
#'     May be missing if no spatial data was supplied.}
#'  \item{"occupied":}{ Integer vector of row indices identifying which sites in the original data are occupied.}
#'  \item{"n_sites":}{ Total number of sites in the original data, including unoccupied.}
#'  \item{"site_weight":}{ Numeric vector of site weights for occupied sites, rescaled to a mean of 1, or `NULL` if all sites are
#'     weighted equally.}
#'  \item{"dissim":}{ A community dissimilarity matrix of class `dist` indicating pairwise phylogenetic dissimilarity
#'     between occupied sites. Missing unless \code{ps_add_dissim()} is called.}
#'  \item{"rescale":}{ Character indicating which branch-length rescaling was applied.}
#' }
#'
#' @seealso [ps_grid()] to convert occurrence point data into a binary or abundance raster that
#' can be used with phylospatial.
#'
#' @examples
#' \donttest{
#' # load species distribution data and phylogeny
#' comm <- terra::rast(system.file("extdata", "moss_comm.tif", package = "phylospatial"))
#' tree <- ape::read.tree(system.file("extdata", "moss_tree.nex", package = "phylospatial"))
#'
#' # construct `phylospatial` object
#' ps <- phylospatial(comm, tree)
#' ps
#' }
#' @export
phylospatial <- function(comm, tree = NULL, spatial = NULL,
                         data_type = c("auto", "probability", "binary", "abundance", "other"),
                         clade_fun = NULL, build = TRUE, check = TRUE, area_tol = 0.01,
                         rescale = c("sum1", "tip1", "raw"), site_weight = NULL, sparse = FALSE){

      # checks
      data_type <- match.arg(data_type)
      stopifnot("Tree must be an object of class 'phylo'." = inherits(tree, c("phylo", "NULL")))
      stopifnot("`sparse` must be TRUE or FALSE." = isTRUE(sparse) || isFALSE(sparse))
      if (!inherits(comm, c("matrix", "Matrix", "SpatRaster", "sf")))
            stop("`comm` must be a `matrix`, `Matrix`, `SpatRaster`, or `sf` object. ",
                 "If you have occurrence point data, use `ps_grid()` to convert it to a gridded community data set first.")
      stopifnot("Spatial reference must be a `SpatRaster` or `sf` object." = inherits(spatial, c("NULL", "SpatRaster", "sf")))
      if(inherits(spatial, "SpatRaster")) stopifnot("`spatial` must have the same number of grid cells as rows in `comm` data matrix." =
                                                          terra::ncell(spatial) == nrow(comm))
      if(inherits(comm, c("matrix", "Matrix"))) stopifnot("`comm` must have column names." = !is.null(colnames(comm)))


      # unpack community and spatial data
      if(inherits(comm, "SpatRaster")){
            spatial <- comm[[1]]
            spatial[] <- NA
            names(spatial) <- NULL
            comm <- if(sparse) rast_to_sparse(comm) else terra::values(comm)
      }
      if(inherits(comm, "sf")){
            spatial <- sf::st_as_sf(sf::st_geometry(comm))
            comm <- as.matrix(sf::st_drop_geometry(comm))
      }
      if(sparse){
            comm <- as_sparse(comm)
      }else if(inherits(comm, "Matrix")){
            check_dense_size(dim(comm), "Creating a `phylospatial` object with `sparse = FALSE`")
            comm <- as.matrix(comm)
      }

      if(is.null(tree)){
            warning("No phylogenetic tree was provided; any analyses using this `phylospatial` object will be non-phylogenetic.")
            tree <- star_tree(comm)
      }
      stopifnot("`tree` must be a rooted phylogeny, but is unrooted." = ape::is.rooted(tree))

      if(!build){
            check <- FALSE
            stopifnot("A `tree` must be provided if `clade_comm = TRUE`." =
                            inherits(tree, "phylo"))
            stopifnot("If `clade_comm = TRUE`, then the taxa in `comm` must match the edges in `tree`, both in number and in order." =
                            ncol(comm) == length(tree$edge.length))
      }
      check_area <- check # (`check` is modified below, before the area check runs)

      # harmonize terminal taxa in tree and community
      if(check){
            tips <- intersect(tree$tip.label, colnames(comm))
            tips <- intersect(tips, colnames(comm)[colSums(comm, na.rm = TRUE) > 0])
            drop <- setdiff(tree$tip.label, tips)
            if(length(drop) > 0){
                  warning("Dropping ", length(drop), " tips from tree that are missing from community matrix or have no occurrences.")
                  tree <- ape::drop.tip(tree, setdiff(tree$tip.label, tips))
            }
            drop <- setdiff(colnames(comm), tips)
            if(length(drop) > 0){
                  warning("Dropping ", length(drop), " taxa from community matrix that have no occurrences or are missing in tree.")
                  tree <- ape::drop.tip(tree, setdiff(tree$tip.label, tips))
            }
            comm <- comm[, tree$tip.label]
      }

      # detect and validate data types
      # (for sparse data, only the nonzero values need checking)
      vals <- if(is_sparse(comm)) c(0, comm@x) else comm
      is_binary <- function(x) identical(as.numeric(as.vector(x)), as.numeric(as.logical(x)))
      if(data_type == "auto"){
            if(any(na.omit(vals) < 0) | any(!is.finite(na.omit(vals)))) stop("Negative or infinite community values detected.")
            if(min(vals, na.rm = TRUE) >= 0 & max(vals, na.rm = TRUE) <= 1) data_type <- "probability"
            if(max(vals, na.rm = TRUE) > 1) data_type <- "abundance"
            if(is_binary(vals)) data_type <- "binary"
            if(build & check) message(paste("Community data type detected:", data_type))
            check <- FALSE
      }
      if(data_type == "binary"){
            if(check) if(! is_binary(vals)) stop("Binary data may only consist of 0 and 1, but other values were detected.")
      }
      if(data_type == "probability"){
            if(check) if(min(vals, na.rm = TRUE) < 0 | max(vals, na.rm = TRUE) > 1) stop("Probability data must be between 0 and 1, but other values were detected.")
      }
      if(data_type == "abundance"){
            if(check) if(min(vals, na.rm = TRUE) < 0) stop("Abundance data must be between nonnegative, but negative values were detected.")
      }
      rm(vals)

      # scale branch lengths
      rescale <- match.arg(rescale)
      tree <- rescale_tree(tree, method = rescale)
      tree <- ape::reorder.phylo(tree) # because methods like TMPD assume this ordering

      # --- trim to occupied sites ---
      n_sites <- nrow(comm)
      occ <- which(rowSums(comm, na.rm = TRUE) > 0)

      # site weights for occupied sites (NULL if all sites are weighted equally)
      site_weight <- prep_site_weight(site_weight, spatial, n_sites, occ, check_area, area_tol)

      if(build){
            # trim BEFORE building clade ranges for performance
            comm <- comm[occ, , drop = FALSE]
      }

      # build clade ranges
      if(data_type == "other" & !inherits(clade_fun, "function")) stop("If `data_type = 'other'`, `clade_fun` must be a custom function.")
      if(is.null(clade_fun)) clade_fun <- get_clade_fun(data_type)
      if(build) comm <- build_tree_ranges(tree, comm, clade_fun, data_type)

      if(!build){
            # for pre-built comm matrices, trim AFTER (since columns already match edges)
            comm <- comm[occ, , drop = FALSE]
      }

      # create phylospatial object
      new_phylospatial(comm, tree, spatial,
                       occupied = occ, n_sites = n_sites,
                       dissim = NULL, data_type = data_type, clade_fun = clade_fun,
                       rescale = rescale, site_weight = site_weight)
}
