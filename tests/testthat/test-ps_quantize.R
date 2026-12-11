test_that("`ps_quantize` runs without error", {
      skip_if_not_installed("nullcat")
      set.seed(123)
      ps <- ps_simulate()
      expect_no_error(ps_quantize(ps))
      expect_no_error(ps_quantize(ps, method = "tswapcat", n_strata = 3))
})

test_that("`ps_quantize` rejects spatial weights", {
      skip_if_not_installed("nullcat")
      set.seed(123)
      ps <- ps_simulate()
      W <- matrix(1, ps$n_sites, ps$n_sites)

      expect_error(ps_quantize(ps, wt_row = W, n_iter = 100), "`wt_row` is no longer supported")
      expect_error(ps_quantize(ps, wt_col = W, n_iter = 100), "`wt_col` is no longer supported")
      expect_no_error(ps_quantize(ps, wt_row = NULL, wt_col = NULL, n_iter = 100))
})


test_that("`ps_quantize` keeps site weights and branch lengths", {
      set.seed(1)
      d <- ps_simulate()
      comm <- ps_expand(d, ps_get_comm(d, spatial = FALSE))
      w <- stats::runif(nrow(comm), 1, 3)
      for(rescale in c("sum1", "tip1", "raw")){
            ps <- suppressMessages(phylospatial(comm, d$tree, spatial = d$spatial, rescale = rescale, site_weight = w))

            # with an identity randomization, the result should reproduce the input
            local_mocked_bindings(quantize = function(x, ...) x)
            r <- ps_quantize(ps)
            expect_equal(r$tree$edge.length, ps$tree$edge.length)
            expect_equal(r$rescale, ps$rescale)
            expect_equal(r$site_weight, ps$site_weight)
            expect_equal(r$comm, ps$comm)
      }
})
