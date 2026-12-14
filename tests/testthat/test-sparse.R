
# dense and sparse versions of the same simulated data set
sparse_pair <- function(data_type = "probability"){
      set.seed(123)
      d <- ps_simulate(data_type = data_type)
      comm <- ps_expand(d, ps_get_comm(d, spatial = FALSE))
      comm[is.na(comm)] <- 0
      list(d = suppressMessages(phylospatial(comm, d$tree, spatial = d$spatial)),
           s = suppressMessages(phylospatial(comm, d$tree, spatial = d$spatial, sparse = TRUE)),
           comm = comm)
}


test_that("sparse construction matches dense construction", {
      for(type in c("probability", "binary", "abundance")){
            p <- sparse_pair(type)
            expect_s4_class(p$s$comm, "dgCMatrix")
            expect_true(is.matrix(p$d$comm))
            expect_equal(unname(as.matrix(p$s$comm)), unname(p$d$comm), tolerance = 1e-12)
            expect_equal(colnames(p$s$comm), colnames(p$d$comm))
            expect_equal(p$s$occupied, p$d$occupied)
            expect_equal(p$s$data_type, p$d$data_type)
      }
})


test_that("sparse construction works with sparse, SpatRaster, and sf inputs", {
      p <- sparse_pair()

      # sparse input
      s <- suppressMessages(phylospatial(Matrix::Matrix(p$comm, sparse = TRUE), p$d$tree,
                                         spatial = p$d$spatial, sparse = TRUE))
      expect_equal(s$comm, p$s$comm)

      # sparse input with sparse = FALSE gives a dense object
      d <- suppressMessages(phylospatial(Matrix::Matrix(p$comm, sparse = TRUE), p$d$tree, spatial = p$d$spatial))
      expect_equal(d$comm, p$d$comm)

      # SpatRaster input, read in blocks
      r <- to_spatial(p$comm, p$d$spatial)
      s <- suppressMessages(phylospatial(r, p$d$tree, sparse = TRUE))
      expect_equal(unname(as.matrix(s$comm)), unname(p$d$comm), tolerance = 1e-12)
      v <- terra::values(r)
      for(bs in c(1, 7 * terra::ncol(r) * terra::nlyr(r), 1e9)){ # one row per block, uneven blocks, one block
            expect_equal(unname(as.matrix(rast_to_sparse(r, block_size = bs))), unname(v))
      }

      # file-backed rasters: single-layer files are read whole, multi-layer files in blocks of rows
      dir <- tempfile()
      dir.create(dir)
      on.exit(unlink(dir, recursive = TRUE))
      f <- file.path(dir, paste0(names(r), ".tif"))
      for(k in 1:3) terra::writeRaster(r[[k]], f[k], datatype = "FLT8S")
      terra::writeRaster(r[[4:terra::nlyr(r)]], file.path(dir, "multi.tif"), datatype = "FLT8S")
      rf <- c(terra::rast(f[1:3]), terra::rast(file.path(dir, "multi.tif")))
      expect_equal(nrow(terra::sources(rf, nlyr = TRUE)), 4)
      expect_equal(unname(as.matrix(rast_to_sparse(rf))), unname(v))
      expect_equal(unname(as.matrix(rast_to_sparse(rf, block_size = 1))), unname(v))
      expect_equal(colnames(rast_to_sparse(rf)), names(r))

      # sf input
      m <- moss("poly")
      x <- ps_get_comm(m)
      d <- suppressWarnings(suppressMessages(phylospatial(x, m$tree)))
      s <- suppressWarnings(suppressMessages(phylospatial(x, m$tree, sparse = TRUE)))
      expect_equal(unname(as.matrix(s$comm)), unname(d$comm), tolerance = 1e-12)
})


test_that("sparse construction treats NAs as zeros and rejects custom clade functions", {
      p <- sparse_pair()
      comm <- p$comm
      comm[comm == 0] <- NA
      s <- suppressMessages(phylospatial(comm, p$d$tree, spatial = p$d$spatial, sparse = TRUE))
      expect_equal(s$comm, p$s$comm)

      expect_error(suppressMessages(phylospatial(p$comm, p$d$tree, sparse = TRUE, clade_fun = max)),
                   "Custom `clade_fun`s are not supported")
      expect_error(phylospatial(p$comm, p$d$tree, sparse = NA), "`sparse` must be TRUE or FALSE")
      expect_error(check_nnz(2^31), "more than the maximum")
})


test_that("sparse clade ranges match dense clade ranges on varied trees", {
      set.seed(2)
      for(tree in list(ape::rtree(40), ape::di2multi(ape::rtree(40), tol = .3))){
            tree <- ape::reorder.phylo(tree)
            tc <- matrix(stats::runif(25 * 40)^4, 25, dimnames = list(NULL, tree$tip.label))
            tc[tc < .2] <- 0
            for(type in c("probability", "abundance")){
                  d <- build_tree_ranges(tree, tc, get_clade_fun(type), type)
                  s <- build_tree_ranges(tree, Matrix::Matrix(tc, sparse = TRUE), get_clade_fun(type), type)
                  expect_equal(unname(as.matrix(s)), unname(d), tolerance = 1e-12)
                  expect_equal(colnames(s), colnames(d))
            }
            tb <- (tc > 0) * 1
            d <- build_tree_ranges(tree, tb, get_clade_fun("binary"), "binary")
            s <- build_tree_ranges(tree, Matrix::Matrix(tb, sparse = TRUE), get_clade_fun("binary"), "binary")
            expect_equal(unname(as.matrix(s)), unname(d))
      }
})


test_that("diversity metrics match for sparse and dense data", {
      m <- metrics()
      if(!requireNamespace("phytools", quietly = TRUE)) m <- setdiff(m, c("MPDN", "VPDN")) # these require phytools
      for(type in c("probability", "binary")){
            p <- sparse_pair(type)
            expect_equal(ps_diversity(p$s, metric = m, spatial = FALSE),
                         ps_diversity(p$d, metric = m, spatial = FALSE), tolerance = 1e-10)
      }
})


test_that("prioritization results match for sparse and dense data", {
      p <- sparse_pair()
      init <- terra::setValues(p$d$spatial, rep(c(0, .5, 0, 0), each = 100))
      cost <- terra::setValues(p$d$spatial, seq(1, 2, length.out = 400))

      a <- ps_prioritize(p$d, init = init, cost = cost, spatial = FALSE, progress = FALSE)
      b <- ps_prioritize(p$s, init = init, cost = cost, spatial = FALSE, progress = FALSE)
      expect_equal(unclass(b), unclass(a))

      set.seed(1); a <- ps_prioritize(p$d, method = "probable", n_reps = 5, max_iter = 20, spatial = FALSE)
      set.seed(1); b <- ps_prioritize(p$s, method = "probable", n_reps = 5, max_iter = 20, spatial = FALSE)
      expect_equal(unclass(b), unclass(a))

      a <- ps_prioritize(p$d, max_iter = 30, progress = FALSE)
      b <- ps_prioritize(p$s, max_iter = 30, progress = FALSE)
      expect_equal(ps_performance(p$s, b), ps_performance(p$d, a))
})


test_that("prioritizr problems match for sparse and dense data", {
      skip_if_not_installed("prioritizr", minimum_version = "9.0.0")
      p <- sparse_pair()
      init <- rep(c(0, .5, 0, 0), each = 100)
      a <- ps_prioritizr(p$d, init = init, objective = "min_set", target = .3, spatial = FALSE)
      b <- ps_prioritizr(p$s, init = init, objective = "min_set", target = .3, spatial = FALSE)
      expect_equal(a$data$rij_matrix, b$data$rij_matrix)
      expect_equal(a$targets$data$targets, b$targets$data$targets)
      expect_no_error(ps_prioritizr(p$s, objective = "min_set", target = .3)) # spatial (densified)
})


test_that("prioritizr feature amounts are trimmed identically for sparse and dense data", {
      set.seed(3)
      a <- matrix(stats::runif(200 * 30)^6, 200)
      a[a < .01] <- 0
      targets <- stats::runif(30, .5, 1)
      d <- prioritizr_amounts(a, targets, tol = .05)
      s <- prioritizr_amounts(Matrix::Matrix(a, sparse = TRUE), targets, tol = .05)
      expect_true(any(d$targets < 1)) # some values were dropped
      expect_equal(unname(as.matrix(s$amounts)), unname(d$amounts))
      expect_equal(s$targets, d$targets)
})


test_that("functions that need dense data convert sparse data within the size limit", {
      p <- sparse_pair()
      expect_equal(ps_dissim(p$s), ps_dissim(p$d))
      expect_equal(terra::values(ps_get_comm(p$s, tips_only = FALSE)), terra::values(ps_get_comm(p$d, tips_only = FALSE)))
      expect_s4_class(ps_get_comm(p$s, spatial = FALSE), "dgCMatrix")
      expect_equal(ps_ordinate(p$s, method = "pca", spatial = FALSE), ps_ordinate(p$d, method = "pca", spatial = FALSE))
      set.seed(1); a <- ps_rand(p$d, n_rand = 3, progress = FALSE, spatial = FALSE)
      set.seed(1); b <- ps_rand(p$s, n_rand = 3, progress = FALSE, spatial = FALSE)
      expect_equal(b, a)
})


test_that("ps_quantize keeps sparse storage, and matches dense results", {
      p <- sparse_pair()

      # replace the randomization with a deterministic permutation of sites, so the sparse and dense paths can be compared
      # without nullcat (this tests the extraction and rebuilding around the randomization)
      local_mocked_bindings(quantize = function(x, ...) x[rev(seq_len(nrow(x))), , drop = FALSE])
      d <- ps_quantize(p$d)
      s <- ps_quantize(p$s)
      expect_s4_class(s$comm, "dgCMatrix")
      expect_true(is.matrix(d$comm))
      expect_equal(unname(as.matrix(s$comm)), unname(d$comm), tolerance = 1e-12)
      expect_equal(s$occupied, d$occupied)
      expect_false(isTRUE(all.equal(unname(as.matrix(s$comm)), unname(as.matrix(p$s$comm))))) # data were permuted

      # the tip matrix is densified for randomization, subject to the size limit
      old <- options(phylospatial.dense_limit = 1e-6)
      on.exit(options(old))
      expect_error(ps_quantize(p$s), "`ps_quantize\\(\\)` requires a dense community matrix")
})


test_that("sparse ps_quantize runs with nullcat", {
      skip_if_not_installed("nullcat", minimum_version = "0.3.0")
      p <- sparse_pair()
      set.seed(1); d <- ps_quantize(p$d, n_iter = 100)
      set.seed(1); s <- ps_quantize(p$s, n_iter = 100)
      expect_s4_class(s$comm, "dgCMatrix")
      expect_equal(unname(as.matrix(s$comm)), unname(d$comm), tolerance = 1e-12)
})


test_that("the dense size limit is enforced", {
      p <- sparse_pair()
      old <- options(phylospatial.dense_limit = 1e-6)
      on.exit(options(old))

      expect_error(ps_dissim(p$s), "`ps_dissim\\(\\)` requires a dense community matrix")
      expect_error(ps_rand(p$s, n_rand = 2, progress = FALSE), "phylospatial.dense_limit")
      expect_error(ps_diversity(p$s, metric = "ShPD"), "Calculating ShPD requires a dense")
      expect_error(ps_get_comm(p$s), "Expanding community data")
      expect_error(suppressMessages(phylospatial(p$s$comm, ape::rtree(3))), "sparse = FALSE")

      # functions that work with sparse data are unaffected
      expect_no_error(ps_diversity(p$s, metric = c("PD", "PE"), spatial = FALSE))
      expect_no_error(ps_prioritize(p$s, max_iter = 5, spatial = FALSE, progress = FALSE))
      expect_no_error(ps_get_comm(p$s, spatial = FALSE))

      options(phylospatial.dense_limit = "big")
      expect_error(ps_dissim(p$s), "must be a single positive number")
})
