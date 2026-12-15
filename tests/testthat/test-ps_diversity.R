# test_that("ps_diversity runs without error on example data", {
#       skip_on_cran() # due to processing time
#       expect_no_error(ps_diversity(moss(), "all"))
#       expect_no_error(ps_diversity(moss("polygon"), "all"))
# })

test_that("ps_diversity runs without error on simulated data of various types", {
      skip_if_not_installed("phytools")
      expect_no_error(ps_diversity(ps_simulate(data_type = "probability"), "all"))
      expect_no_error(ps_diversity(ps_simulate(data_type = "binary"), "all"))
      expect_no_error(ps_diversity(ps_simulate(data_type = "abundance"), "all"))
      expect_no_error(ps_diversity(ps_simulate(spatial_type = "none"), "all"))
})

test_that("diversity measures match canaper, for binary data", {
      skip_if_not_installed("canaper")

      # simulate data
      ps <- ps_simulate(data_type = "binary")
      div <- ps_diversity(ps, c("PD", "PE", "RPD", "RPE"), spatial = FALSE)
      cpr <- ps_canaper(ps, n_reps = 3, n_iterations = 3, spatial = FALSE)

      # PD and PE: expect exact match
      d <- na.omit(cbind(div[,"PD"], cpr[,"pd_obs"]))
      expect_equal(d[,1], d[,2])
      d <- na.omit(cbind(div[,"PE"], cpr[,"pe_obs"]))
      expect_equal(d[,1], d[,2])

      # RPD and RPE: expect exact match after scaling
      n <- nrow(ps$tree$edge)
      d <- na.omit(cbind(div[,"RPD"], cpr[,"rpd_obs"] / n))
      expect_equal(d[,1], d[,2])
      d <- na.omit(cbind(div[,"RPE"], cpr[,"rpe_obs"] / n))
      expect_equal(d[,1], d[,2])
})


test_that("diversity measures match `adiv::evodiv()` and `hillR::hill_phylo()` for abundance data", {

      skip_if_not_installed("hillR")

      requireNamespace("hillR", quietly = TRUE)

      # simulate data
      ps <- ps_simulate(data_type = "abundance")

      # diversity metrics (ps_diversity with spatial=FALSE returns full-extent matrix)
      div <- as.data.frame(ps_diversity(ps, spatial = FALSE, metric = c("ShPD", "SiPD")))
      div <- div[ps$occupied, ]

      # ps_get_comm with spatial=FALSE returns occupied-only matrix — use directly
      tip_comm <- ps_get_comm(ps, tips_only = TRUE, spatial = FALSE)

      h <- data.frame(
            Shannon = hillR::hill_phylo(tip_comm, ps$tree, q = 1),
            Simpson = hillR::hill_phylo(tip_comm, ps$tree, q = 2))

      # test
      scl <- function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
      expect_equal(scl(div$SiPD), scl(h$Simpson))
      expect_equal(scl(div$ShPD), scl(log(h$Shannon))) # hillR's version is exp(entropy)
})


test_that("MPD matches picante", {
      skip_if_not_installed("picante")
      requireNamespace("picante", quietly = TRUE)

      ps <- ps_simulate(data_type = "binary")
      tip_comm <- ps_get_comm(ps, spatial = FALSE)  # occupied-only
      colnames(tip_comm) <- ps$tree$tip.label
      dis <- ape::cophenetic.phylo(ps$tree)
      expect_equal(picante::mpd(tip_comm, dis),
                   ps_diversity(ps, metric = "MPDT", spatial = FALSE)[ps$occupied, ])
})


test_that("vectorized MPD and VPD match per-site calculations", {
      set.seed(5)
      tree <- ape::rtree(12)
      x <- ape::cophenetic.phylo(tree)
      x[2, 5] <- x[5, 2] <- NA # excluded pair
      comm <- matrix(stats::runif(20 * 12)^2, 20)
      comm[3, 4] <- NA
      comm[4, ] <- 0
      comm[5, -1] <- 0 # only one lineage present
      for(variance in c(FALSE, TRUE)){
            v <- mpd_weighted_rows(comm, x, variance = variance)
            ref <- apply(comm, 1, function(p) mpd_weighted(x, p, variance = variance))
            expect_equal(v, ref, tolerance = 1e-10)
      }
})

test_that("MPDT and VPDT use distances in the same order as the community matrix", {
      set.seed(6)
      tree <- ape::ladderize(ape::rtree(15)) # terminal edges not in tip-number order
      comm <- matrix(stats::runif(30 * 15), 30, dimnames = list(NULL, tree$tip.label))
      ps <- suppressMessages(phylospatial(comm, tree, check = FALSE))
      tips <- tip_indices(ps$tree)
      expect_false(identical(ps$tree$edge[tips, 2], seq_along(tips)))

      # reference: distances looked up by taxon name
      tc <- ps$comm[, tips]
      d <- ape::cophenetic.phylo(ps$tree)[colnames(tc), colnames(tc)]
      div <- ps_diversity(ps, metric = c("MPDT", "VPDT"), spatial = FALSE)
      expect_equal(div[, "MPDT"], apply(tc, 1, function(p) mpd_weighted(d, p)), tolerance = 1e-10)
      expect_equal(div[, "VPDT"], apply(tc, 1, function(p) mpd_weighted(d, p, variance = TRUE)), tolerance = 1e-10)
})
