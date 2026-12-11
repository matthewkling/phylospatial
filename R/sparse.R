# ---- Sparse community matrix support ----
#
# `phylospatial` objects can store their community matrix (`ps$comm`) as a sparse `dgCMatrix` from the Matrix package
# (see the `sparse` argument to `phylospatial()`). Functions that can work with sparse data directly do so; functions
# that require a dense matrix convert it with `as_dense()`, which refuses to create matrices larger than the limit
# set by `options(phylospatial.dense_limit)` (in GB).


# whether `x` is a sparse matrix from the Matrix package
is_sparse <- function(x) inherits(x, "sparseMatrix")


# convert a dense or sparse matrix to a double-precision `dgCMatrix`, treating NA values as zero
as_sparse <- function(x){
      if(is_sparse(x)){
            if(anyNA(x@x)) x@x[is.na(x@x)] <- 0
      }else{
            if(anyNA(x)) x[is.na(x)] <- 0
      }
      x <- methods::as(methods::as(methods::as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
      drop0(x)
}


# size limit, in GB, for dense community matrices created from sparse ones
dense_limit <- function(){
      lim <- getOption("phylospatial.dense_limit", 2)
      if(!is.numeric(lim) || length(lim) != 1 || is.na(lim) || lim <= 0)
            stop("`options(phylospatial.dense_limit)` must be a single positive number (a size in GB).", call. = FALSE)
      lim
}


# size in GB of a dense double matrix with dimensions `dim`
dense_gb <- function(dim) prod(as.numeric(dim)) * 8 / 2^30


# stop if a dense matrix with dimensions `dim` would exceed the size limit
check_dense_size <- function(dim, what = "This operation"){
      gb <- dense_gb(dim)
      lim <- dense_limit()
      if(gb > lim) stop(what, " requires a dense community matrix, which would take ", signif(gb, 3),
                        " GB of memory, more than the limit of ", lim, " GB. To proceed anyway, raise the limit with ",
                        "`options(phylospatial.dense_limit = ", ceiling(gb), ")`, or larger.", call. = FALSE)
      invisible(gb)
}


# convert a sparse matrix to a dense one, subject to the size limit (dense inputs are returned unchanged)
as_dense <- function(x, what = "This operation"){
      if(!is_sparse(x)) return(x)
      check_dense_size(dim(x), what)
      as.matrix(x)
}


# convert the community matrix of a `phylospatial` object to dense, subject to the size limit
ps_dense <- function(ps, what = "This function"){
      if(is_sparse(ps$comm)) ps$comm <- as_dense(ps$comm, what)
      ps
}


# stop if a sparse matrix would have more nonzero values than the Matrix package supports
check_nnz <- function(n){
      if(n > .Machine$integer.max) stop("The community data contain ", format(n, big.mark = ","), " nonzero values, ",
                                        "more than the maximum of ", format(.Machine$integer.max, big.mark = ","),
                                        " supported for sparse matrices.", call. = FALSE)
}


# Read the cell values of a multi-layer SpatRaster into a sparse matrix (cells x layers) without holding a dense copy
# of the full data set in memory. NA values are treated as zero. Layers are read in groups by source file: a layer that
# is the only one in its file is read whole, which is fastest for stacks with a file per taxon, while files with
# multiple layers are read in blocks of rows (of about `block_size` values), since reading a single layer from a
# multi-layer file can require reading the whole file.
rast_to_sparse <- function(r, block_size = 1e7){
      nl <- terra::nlyr(r)
      I <- vector("list", nl) # row indices of nonzero values in each layer
      X <- vector("list", nl) # nonzero values in each layer

      src <- terra::sources(r, nlyr = TRUE)
      layer_groups <- split(seq_len(nl), rep(seq_len(nrow(src)), src$nlyr))
      for(layers in layer_groups){
            if(length(layers) == 1){
                  v <- terra::values(r[[layers]], mat = FALSE)
                  i <- which(v != 0)
                  I[[layers]] <- i
                  X[[layers]] <- v[i]
            }else{
                  m <- rast_rows_to_sparse(r[[layers]], block_size)
                  for(k in seq_along(layers)){
                        idx <- seq.int(m@p[k] + 1L, length.out = m@p[k + 1L] - m@p[k])
                        I[[layers[k]]] <- m@i[idx] + 1L
                        X[[layers[k]]] <- m@x[idx]
                  }
            }
      }

      check_nnz(sum(as.numeric(lengths(I))))
      methods::new("dgCMatrix", Dim = as.integer(c(terra::ncell(r), nl)), p = c(0L, cumsum(lengths(I))),
                   i = unlist(I, use.names = FALSE) - 1L, x = as.numeric(unlist(X, use.names = FALSE)),
                   Dimnames = list(NULL, names(r)))
}


# Read a multi-layer SpatRaster into a sparse matrix in blocks of rows (see `rast_to_sparse()`)
rast_rows_to_sparse <- function(r, block_size = 1e7){
      nr <- terra::nrow(r)
      nc <- terra::ncol(r)
      nl <- terra::nlyr(r)
      rows_per_block <- max(1, floor(block_size / (nc * nl)))
      starts <- seq(1, nr, by = rows_per_block)

      terra::readStart(r)
      on.exit(terra::readStop(r))
      blocks <- lapply(starts, function(row){
            n <- min(rows_per_block, nr - row + 1)
            v <- terra::readValues(r, row = row, nrows = n, col = 1, ncols = nc, mat = TRUE)
            methods::as(as_sparse(v), "TsparseMatrix")
      })

      offsets <- (starts - 1) * nc
      sparseMatrix(i = unlist(Map(function(b, o) b@i + 1L + o, blocks, offsets), use.names = FALSE),
                   j = unlist(lapply(blocks, function(b) b@j + 1L), use.names = FALSE),
                   x = unlist(lapply(blocks, function(b) b@x), use.names = FALSE),
                   dims = c(nr * nc, nl))
}


# Sparse version of `build_tree_ranges()` for the built-in data types. Each clade's nonzero sites are the union of
# its children's nonzero sites, so the cost is proportional to the number of nonzero values in the result.
build_tree_ranges_sparse <- function(tree, tip_comm, data_type){
      tip_comm <- as_sparse(tip_comm)
      n <- nrow(tip_comm)
      nodes <- tree$edge[, 2]
      ntips <- length(tree$tip.label)
      ne <- nrow(tree$edge)

      # row indices (I) and values (X) of the nonzero entries in each edge's column
      I <- vector("list", ne)
      X <- vector("list", ne)
      p <- tip_comm@p
      for(e in which(nodes <= ntips)){
            j <- nodes[e]
            r <- seq.int(p[j] + 1L, length.out = p[j + 1L] - p[j])
            I[[e]] <- tip_comm@i[r] + 1L
            X[[e]] <- tip_comm@x[r]
      }

      child_edges <- child_edge_list(tree)
      post <- ape::reorder.phylo(tree, "postorder", index.only = TRUE)
      acc <- numeric(n) # accumulator, reset to zero after each clade
      for(e in post[nodes[post] > ntips]){
            kids <- child_edges[[nodes[e]]]
            u <- sort.int(unique.default(unlist(I[kids], use.names = FALSE)), method = "radix")
            I[[e]] <- u
            if(data_type == "binary"){
                  X[[e]] <- rep(1, length(u))
                  next
            }
            for(k in kids){
                  v <- if(data_type == "probability") log1p(-X[[k]]) else X[[k]]
                  acc[I[[k]]] <- acc[I[[k]]] + v
            }
            out <- acc[u]
            acc[u] <- 0
            X[[e]] <- if(data_type == "probability") -expm1(out) else out # 1 - prod(1 - x)
      }

      check_nnz(sum(as.numeric(lengths(I))))
      methods::new("dgCMatrix", Dim = c(n, ne), p = c(0L, cumsum(lengths(I))),
                   i = unlist(I, use.names = FALSE) - 1L, x = unlist(X, use.names = FALSE))
}
