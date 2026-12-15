test_that("`ps_prioritize()` runs without error on example data", {
      ps <- ps_simulate(n_tips = 5, n_x = 5, n_y = 5, data_type = "prob")
      expect_no_error(ps_prioritize(ps, progress = FALSE))
      expect_no_error(ps_prioritize(ps, cost = 1:ps$n_sites, progress = FALSE))
      expect_no_error(suppressWarnings(ps_prioritize(ps, lambda = -2, progress = FALSE)))

      protected <- terra::setValues(ps$spatial, seq(0, 1, length.out = terra::ncell(ps$spatial)))
      expect_no_error(ps_prioritize(ps, protected, method = "prob", n_reps = 10, progress = FALSE))
      if(requireNamespace("furrr")) expect_no_error(ps_prioritize(ps, protected, method = "prob",
                                                                  n_reps = 10, progress = FALSE,
                                                                  n_cores = 2))

      # check tolerance for NA values
      comm <- ps_get_comm(ps)
      comm[1] <- NA
      ps2 <- phylospatial(comm, ps$tree)
      expect_no_error(ps_prioritize(ps2, progress = FALSE))
})

test_that("`init` and `cost` accept vectors, rasters, and sf objects equivalently", {
      ps <- ps_simulate(n_tips = 5, n_x = 5, n_y = 5, data_type = "prob", seed = 1)
      polys <- sf::st_as_sf(terra::as.polygons(ps_get_comm(ps), aggregate = FALSE,
                                               na.rm = FALSE, round = FALSE))
      ps_sf <- phylospatial(polys, ps$tree, data_type = "probability", check = FALSE)
      expect_equal(ps_sf$occupied, ps$occupied, ignore_attr = TRUE)
      init <- seq(0, 1, length.out = ps$n_sites)
      cost <- seq(1, 2, length.out = ps$n_sites)
      init_r <- terra::setValues(ps$spatial[[1]], init)
      init_sf <- sf::st_sf(data.frame(init = init), geometry = sf::st_geometry(ps_sf$spatial))
      cost_sf <- sf::st_sf(data.frame(cost = cost), geometry = sf::st_geometry(ps_sf$spatial))

      expected <- prioritize_inputs(ps, init, cost)
      expect_equal(prioritize_inputs(ps, init_r, cost), expected)
      expect_equal(prioritize_inputs(ps_sf, init_sf, cost_sf), expected)
      expect_no_error(ps_prioritize(ps_sf, init = init_sf, cost = cost_sf, progress = FALSE))
})

test_that("`plot_lambda()` runs without error", {
      expect_no_error(plot_lambda())
})

test_that("unselected sites get the lowest priority and don't inflate summaries", {
      set.seed(1)
      ps <- ps_simulate(n_tips = 5, n_x = 6, n_y = 6, data_type = "prob")
      n_occ <- nrow(ps$comm)

      p <- ps_prioritize(ps, max_iter = 4, spatial = FALSE, progress = FALSE)[ps$occupied]
      expect_equal(sort(p[p <= 4]), 1:4)
      expect_true(all(p[p > 4] == n_occ))

      # every rep ranks exactly 10 sites, so `top10` proportions must sum to 10 across sites
      pp <- ps_prioritize(ps, method = "prob", n_reps = 20, max_iter = 10, spatial = FALSE, progress = FALSE)
      expect_equal(sum(pp[ps$occupied, "top10"]), 10)
      expect_true(all(pp[ps$occupied, "priority"] >= (1 + 10) / 2 * 10 / n_occ))
})


# full-evaluation forward stepwise selection (every site evaluated at every step), as a reference for the
# lazy-greedy algorithm used by `ps_prioritize()` for optimal prioritizations with lambda >= 0
full_greedy_ranks <- function(ps, init = NULL, cost = NULL, lambda = 1, protection = 1, max_iter = NULL){
      e <- edge_weights(ps)
      m <- as.matrix(range_fractions(ps))
      inputs <- prioritize_inputs(ps, init, cost)
      p <- inputs$init
      cost <- inputs$cost
      n <- nrow(m)
      n_iter <- if(is.null(max_iter)) n else min(max_iter, n)
      y <- rep(NA_integer_, n)
      for(i in seq_len(n_iter)){
            b <- colSums(m * p)
            v <- sum(e * benefit(b, lambda))
            dp <- protection - p
            dp[dp <= 0] <- NA
            mv <- sapply(seq_len(n), function(j){
                  if(is.na(dp[j])) return(NA)
                  (sum(e * benefit(b + m[j, ] * dp[j], lambda)) - v) / cost[j]
            })
            if(all(is.na(mv))) break
            j <- which.max(mv)
            p[j] <- protection
            y[j] <- i
      }
      y
}

test_that("lazy-greedy optimal prioritization matches full evaluation", {
      lazy_ranks <- function(ps, ...){
            r <- ps_prioritize(ps, ..., spatial = FALSE, progress = FALSE)
            attr(r, "prioritization")$ranks[, 1]
      }
      for(type in c("probability", "binary", "abundance")){
            set.seed(1)
            ps <- ps_simulate(n_tips = 20, n_x = 10, n_y = 10, data_type = type)
            n <- nrow(ps$comm)
            cost <- ps_expand(ps, stats::runif(n, 1, 3))[, 1]
            init <- ps_expand(ps, stats::rbinom(n, 1, .15) * stats::runif(n))[, 1]
            args <- list(list(),
                         list(lambda = 0),
                         list(lambda = 0.5),
                         list(lambda = -0.5), # (full-evaluation path)
                         list(cost = cost),
                         list(init = init),
                         list(protection = .5),
                         list(protection = .5, init = init, cost = cost),
                         list(max_iter = 20))
            for(a in args){
                  expect_identical(do.call(lazy_ranks, c(list(ps), a)),
                                   do.call(full_greedy_ranks, c(list(ps), a)))
            }
      }

      # site weights, and sparse storage
      set.seed(2)
      ps <- ps_simulate(n_tips = 20, n_x = 10, n_y = 10)
      comm <- ps_expand(ps, ps_get_comm(ps, spatial = FALSE))
      comm[is.na(comm)] <- 0
      w <- suppressMessages(phylospatial(comm, ps$tree, spatial = ps$spatial, site_weight = stats::runif(nrow(comm), .5, 2)))
      expect_identical(lazy_ranks(w), full_greedy_ranks(w))
      comm[comm < .3] <- 0
      s <- suppressMessages(phylospatial(comm, ps$tree, spatial = ps$spatial, sparse = TRUE))
      expect_identical(lazy_ranks(s), full_greedy_ranks(s))
})

test_that("range_fractions_t matches the transpose of range_fractions", {
      set.seed(3)
      ps <- ps_simulate()
      comm <- ps_expand(ps, ps_get_comm(ps, spatial = FALSE))
      comm[is.na(comm)] <- 0
      comm[comm < .3] <- 0
      w <- stats::runif(nrow(comm), .5, 2)
      for(sparse in c(FALSE, TRUE)){
            x <- suppressMessages(phylospatial(comm, ps$tree, spatial = ps$spatial, site_weight = w, sparse = sparse))
            expect_identical(as.matrix(range_fractions_t(x)), unname(t(as.matrix(range_fractions(x)))))
      }
})


test_that("probable prioritization reduces to optimal when `trans` always picks the best site", {
      set.seed(4)
      ps <- ps_simulate(n_tips = 20, n_x = 10, n_y = 10)
      best_only <- function(x) replace(0 * x, which.max(x), 1)
      p <- ps_prioritize(ps, method = "probable", trans = best_only, n_reps = 2, summarize = FALSE, spatial = FALSE)
      ranks <- attr(p, "prioritization")$ranks
      expect_identical(ranks[, 1], full_greedy_ranks(ps))
      expect_identical(ranks[, 2], full_greedy_ranks(ps))
})
