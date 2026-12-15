# ---- Occupancy/expansion helpers ----

#' Expand occupied-only results to full spatial extent
#'
#' Takes a matrix or vector computed on occupied sites only and expands it
#' back to the full site grid, inserting `NA` for unoccupied sites. This is
#' useful when performing custom analyses on `ps$comm` (which contains only
#' occupied sites) and mapping the results back to the full raster or spatial
#' object.
#'
#' @param ps A `phylospatial` object.
#' @param x A matrix (or vector) with `nrow(ps$comm)` rows (i.e. one row per occupied site).
#' @param spatial Logical: if `TRUE`, convert the expanded result to a spatial object
#'    using `ps$spatial`. Default is `FALSE`.
#' @return If `spatial = FALSE`, a matrix with `ps$n_sites` rows and `NA` for unoccupied
#'    sites. If `spatial = TRUE`, a `SpatRaster` or `sf` object.
#' @examples
#' ps <- ps_simulate()
#'
#' # custom analysis on the occupied-only community matrix
#' site_totals <- matrix(rowSums(ps$comm), ncol = 1)
#' colnames(site_totals) <- "total"
#'
#' # expand to full extent as a matrix
#' ps_expand(ps, site_totals)
#'
#' # expand and convert to spatial
#' ps_expand(ps, site_totals, spatial = TRUE)
#' @export
ps_expand <- function(ps, x, spatial = FALSE){
      if(is_sparse(x)){
            check_dense_size(c(ps$n_sites, ncol(x)), "Expanding community data to the full set of sites")
            x <- as.matrix(x)
      }
      if(!is.matrix(x)) x <- matrix(x, ncol = 1)
      out <- matrix(NA_real_, ps$n_sites, ncol(x))
      colnames(out) <- colnames(x)
      out[ps$occupied, ] <- x
      if(spatial && !is.null(ps$spatial)){
            out <- to_spatial(out, ps$spatial)
      }
      out
}

occupied <- function(ps){
      ps$occupied
}


# ---- Spatial conversion ----

#' Convert a site-by-variable matrix into a SpatRaster or sf object
#'
#' @param m Matrix or vector with the same number of rows as sites in `template`. Note that
#'   `ps$comm` contains only occupied sites and must be expanded with `ps_expand()` before
#'   passing to this function.
#' @param template `SpatRaster` layer with number of cells equal to the number of rows in m,
#' or `sf` data frame with same number of rows as m.
#'
#' @return `SpatRaster` with a layer for every column in \code{m}, or `sf` data frame with
#' a variable for every column in \code{m}, depending on the data type of \code{template}.
#' @examples
#' ps <- moss()
#' # ps$comm contains only occupied sites, so expand before converting:
#' to_spatial(ps_expand(ps, ps$comm[, 1:5]), ps$spatial)
#' @export
to_spatial <- function(m, template){
      if(!inherits(m, "matrix")) m <- matrix(m, ncol = 1)
      if(inherits(template, "SpatRaster")){
            a <- array(m,
                       c(ncol(template), nrow(template), ncol(m)),
                       list(NULL, NULL, colnames(m)))
            s <- terra::rast(apply(aperm(a, c(2, 1, 3)), 3, function(x){
                  y <- template
                  terra::values(y) <- x
                  return(y)
            }))
            if(!is.null(colnames(m))){
                  names(s) <- colnames(m)
                  terra::varnames(s) <- colnames(m)
            }
      }
      if(inherits(template, "sf")){
            s <- sf::st_sf(as.data.frame(m), geometry = sf::st_geometry(template))
      }
      if(!inherits(template, c("SpatRaster", "sf"))){
            s <- m
      }
      s
}


#' Get `phylospatial` community data
#'
#' @param ps \code{phylospatial} object.
#' @param tips_only Logical indicating whether only the terminal taxa (TRUE, the default) or all taxa (FALSE) should be returned.
#' @param spatial Logical indicating whether a spatial (`SpatRaster` or `sf`) object should be returned. Default is `TRUE`;
#'    if `FALSE`, a matrix is returned.
#'
#' @return If `spatial = TRUE`, a `SpatRaster` or `sf` object with a
#'    layer/column for every taxon, with `NA` for unoccupied sites. If
#'    `spatial = FALSE`, a matrix containing only occupied sites (i.e.,
#'    with `nrow` equal to the number of occupied sites, not the total
#'    number of grid cells). Use `ps_expand()` to expand an occupied-only
#'    matrix back to the full spatial extent if needed.
#' @examples
#' ps <- ps_simulate()
#'
#' # the defaults return a spatial object of terminal taxa distributions:
#' ps_get_comm(ps)
#'
#' # get distributions for all taxa, as a matrix
#' pcomm <- ps_get_comm(ps, tips_only = FALSE, spatial = FALSE)
#'
#' @export
ps_get_comm <- function(ps, tips_only = TRUE, spatial = TRUE){
      enforce_ps(ps)
      comm <- ps$comm
      if(tips_only) comm <- comm[, tip_indices(ps$tree)]
      if(spatial){
            enforce_spatial(ps)
            comm <- ps_expand(ps, comm, spatial = TRUE)
      }
      comm
}


# ---- Clade range building ----

get_clade_fun <- function(data_type){
      switch(data_type,
             "binary" = function(x) ifelse(any(x == 1), 1, 0),
             "probability" = function(x) 1 - prod(1 - x),
             "abundance" = sum)
}


# Build the community matrix for every edge of `tree` (terminals and clades) from a terminal-taxon community matrix.
# For the built-in data types, each clade is computed from its child clades in postorder, which gives the same
# values as computing it from all of its descendant terminals (since "any", "1 - prod(1 - x)", and "sum" are all
# associative) at a cost proportional to the number of edges rather than the total size of all clades.
# Custom `clade_fun`s are not assumed to be associative, so they are applied to all descendant terminals;
# `descendants` can be precomputed for these to speed up repeated calls.
# Whether `clade_fun` is NULL or the default for a built-in `data_type`, in which case clade ranges can be
# built with the fast data-type-specific code in `build_tree_ranges()` rather than by calling `clade_fun`.
is_default_clade_fun <- function(clade_fun, data_type){
      data_type %in% c("binary", "probability", "abundance") &&
            (is.null(clade_fun) || identical(clade_fun, get_clade_fun(data_type), ignore.environment = TRUE))
}


build_tree_ranges <- function(tree, tip_comm, clade_fun, data_type, descendants = NULL){

      ntaxa <- nrow(tree$edge)
      nodes <- tree$edge[, 2]
      ntips <- length(tree$tip.label)

      if(is_sparse(tip_comm)){
            if(!is_default_clade_fun(clade_fun, data_type))
                  stop("Custom `clade_fun`s are not supported for sparse community data.", call. = FALSE)
            comm <- build_tree_ranges_sparse(tree, tip_comm, data_type)
            colnames(comm) <- edge_names(tree, colnames(tip_comm))
            return(comm)
      }

      comm <- matrix(NA_real_, nrow = nrow(tip_comm), ncol = ntaxa)

      # Handle tips (same for all data types)
      tip_edges <- which(nodes <= ntips)
      comm[, tip_edges] <- tip_comm[, nodes[tip_edges]]

      # Handle internal nodes
      internal_edges <- which(nodes > ntips)

      if(is_default_clade_fun(clade_fun, data_type)){

            # combine child columns in postorder (in C++; see src/tree_ranges.cpp): binary = any child present,
            # probability = 1 - prod(1 - x), abundance = sum. (`comm` is modified in place.)
            child_edges <- child_edge_list(tree)
            post <- ape::reorder.phylo(tree, "postorder", index.only = TRUE)
            post <- post[nodes[post] > ntips]
            kids <- child_edges[nodes[post]]
            build_clades_dense_cpp(comm, post - 1L, c(0L, cumsum(lengths(kids))), unlist(kids) - 1L,
                                   match(data_type, c("binary", "probability", "abundance")) - 1L)

      } else {
            if(is.null(descendants)) descendants <- precompute_descendants(tree)
            for(e in internal_edges) {
                  tips <- descendants[[nodes[e]]]
                  if(length(tips) == 1) {
                        comm[, e] <- tip_comm[, tips]
                  } else {
                        comm[, e] <- apply(tip_comm[, tips, drop = FALSE], 1, clade_fun)
                  }
            }
      }

      colnames(comm) <- edge_names(tree, colnames(tip_comm))
      comm
}


# column names for a community matrix with a column per edge: tip names for terminal edges, and "clade1", "clade2", etc.
edge_names <- function(tree, tip_names){
      cnames <- tip_names[tree$edge[, 2]]
      na_idx <- is.na(cnames)
      if(any(na_idx)) cnames[na_idx] <- paste0("clade", 1:sum(na_idx))
      cnames
}


# List giving, for each node number, the indices of the edges leading to its children (NULL for tips)
child_edge_list <- function(tree){
      out <- vector("list", max(tree$edge))
      kids <- split(seq_len(nrow(tree$edge)), tree$edge[, 1])
      out[as.integer(names(kids))] <- kids
      out
}


#' Precompute descendant tips for each node
#'
#' Called once before randomization loops to avoid recomputing tree structure.
#'
#' @param tree A phylo object
#' @return A list where element i contains the tip indices descending from node i
#' @keywords internal
precompute_descendants <- function(tree) {
      ntaxa <- nrow(tree$edge)
      nodes <- tree$edge[, 2]
      ntips <- length(tree$tip.label)

      desc <- vector("list", max(nodes))
      for (i in 1:ntips) desc[[i]] <- i

      child_edges <- child_edge_list(tree)
      post <- ape::reorder.phylo(tree, "postorder", index.only = TRUE)
      for (i in post) {
            node <- nodes[i]
            if (node > ntips) {
                  children <- nodes[child_edges[[node]]]
                  desc[[node]] <- unique(unlist(desc[children]))
            }
      }
      desc
}


# ---- Distance helpers ----

# weighted mean nearest taxon/terminal distance
# NB: works for binary and abundance data but NOT probability
mntd_weighted <- function(x, w){
      diag(x) <- NA
      i <- which(w > 0)
      if(length(i) < 2) return(NA)
      w <- w[i]
      x <- x[i, i, drop = FALSE]
      x <- apply(x, 1, min, na.rm = TRUE)
      sum(x * w) / sum(w)
}


#' Pairwise distances among clades or nodes
#'
#' This function runs `ape::dist.nodes()` with some additional filtering and sorting. By default,
#' it returns distances between every pair of non-nested clades, i.e. every pair of collateral (non-lineal) nodes
#' including terminals and internal nodes. Package `phytools` is required for this function.
#'
#' @param tree A phylogeny of class `"phylo"`.
#' @param lineal Logical indicating whether to retain distances for pairs of nodes that are lineal ancestors/descendants.
#'    If `FALSE` (the default), these are set to `NA`, retaining values only for node pairs that are collateral kin.
#' @param edges Logical indicating whether to return a distance matrix with a row for every edge in `tree`.
#'    If `TRUE` (the default), rows/columns of the result correspond to `tree$edge`. If `FALSE`, rows/columns
#'    correspond to nodes as in `ape::dist.nodes()`.
#' @return A matrix of pairwise distances between nodes.
#' @examples
#' if(requireNamespace("phytools", quietly = TRUE)){
#'   clade_dist(ape::rtree(10))
#' }
#' @export
clade_dist <- function(tree, lineal = FALSE, edges = TRUE){

      # node distances
      d <- ape::dist.nodes(tree)

      # set distances between nodes and their descendants to NA
      if(!lineal){
            if(!requireNamespace("phytools", quietly = TRUE)){
                  stop("Package `phytools` is required for function clade_dist with `lineal = FALSE`.")
            }

            d <- sapply(1:nrow(d), function(i) replace(d[i,], phytools::getDescendants(tree, i), NA))
            d <- d * t(d/d)
            diag(d) <- NA
      }

      # switch from node order to edge order, and exclude root node
      if(edges){
            d <- d[tree$edge[,2], tree$edge[,2]]
            colnames(d) <- rownames(d)
      }

      return(d)
}


# ---- Other utility functions ----

star_tree <- function(comm){
      n <- ncol(comm)
      edges <- matrix(NA, n, 2)
      edges[,1] <- n + 1
      edges[,2] <- 1:n
      tree <- list(edge = edges, edge.length = rep(1/n, n),
                   Nnode = 1, tip.label = colnames(comm))
      class(tree) <- "phylo"
      tree <- ape::root(tree, outgroup = 1, resolve.root = TRUE)
      return(tree)
}


enforce_ps <- function(x){
      if(! inherits(x, "phylospatial")) stop(paste0("Input `ps` data set must be an object of class `phylospatial` created by the `phylospatial()` or `ps_simulate()` function.",
                                                    " Instead, an obect of class `", paste(class(x), collapse = "; "), "` was provided."))
}

enforce_spatial <- function(x) stopifnot("This function only works with `phylospatial` objects that contain spatial data." = !is.null(x$spatial))

# this gives the position in the edge list, not the node INDEX per se (the number contained in edge list)
tip_indices <- function(tree, invert = FALSE) which(tree$edge[,2] %in% setdiff(tree$edge[,2], tree$edge[,1]) != invert)


# Pairwise weights (`wt_row`, `wt_col`) are no longer supported. Weighting which
# pairs of rows exchange values in a swap chain does not, in general, give a
# constrained null: with connected (e.g. distance-decay) weights the chain converges
# to the unconstrained null. Site groups (`site_groups`) replace them.
check_no_weights <- function(wt_row = NULL, wt_col = NULL) {
      supplied <- c("wt_row", "wt_col")[!c(is.null(wt_row), is.null(wt_col))]
      if (length(supplied) == 0) return(invisible(NULL))
      msg <- paste0(
            paste0("`", supplied, "`", collapse = " and "),
            if (length(supplied) == 1) " is" else " are",
            " no longer supported and must be NULL. ",
            "Weighting which pairs of sites exchange values does not produce a spatially ",
            "constrained null model: with distance-decay weights, the result converges to ",
            "the unconstrained null as `n_iter` grows. Use `site_groups` instead, to randomize ",
            "within fixed groups of sites, or within random spatial tilings from `ps_tile_groups()`.")
      stop(simpleError(msg, call = sys.call(-1)))
}
