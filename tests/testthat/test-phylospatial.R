test_that("phylospatial function works on example data", {
      ps <- moss()
      expect_no_error(phylospatial(ps_get_comm(ps), ps$tree))

      ps <- moss("polygon")
      expect_no_error(phylospatial(ps_get_comm(ps), ps$tree))

      # test taxonomic reconciliation
      expect_warning(x <- phylospatial(ps_get_comm(ps)[, -3],
                                       ape::drop.tip(ps$tree, 1)),
                     "Dropping")
})

test_that("taxa are not scrambled during data transformations", {
      ps <- ps_simulate()
      # ps_get_comm with spatial=FALSE returns occupied-only matrix;
      # expand it back to full extent so it can round-trip through the constructor
      comm <- ps_expand(ps, ps_get_comm(ps, spatial = FALSE))

      ps2 <- phylospatial(comm, ps$tree)
      comm2 <- ps_get_comm(ps2, spatial = FALSE)

      species <- sample(ps$tree$tip.label, 1) # select a random species
      expect_equal(ps$comm[, species], comm2[, species])
})

test_that("disabling `build` works", {
      ps <- ps_simulate()
      # build=FALSE expects a clade comm matching tree edges;
      # ps$comm is already occupied-only, expand it for the constructor
      comm_full <- ps_expand(ps, ps_get_comm(ps, tips_only = FALSE, spatial = FALSE))
      expect_no_error(phylospatial(comm_full,
                                   ps$tree,
                                   build = FALSE))
})

test_that("functions work without a phylogeny", {
      comm <- ps_get_comm(ps_simulate())
      ps <- expect_no_error(suppressWarnings(phylospatial(comm)))
      expect_no_error(ps_diversity(ps))
      expect_no_error(ps_dissim(ps))
})


test_that("custom clade_fun is used to build clade ranges", {
      set.seed(1)
      ps <- ps_simulate(data_type = "probability")
      comm <- ps_expand(ps, ps_get_comm(ps, spatial = FALSE))
      clade <- ps$tree$edge[, 2] > length(ps$tree$tip.label)

      default <- suppressMessages(phylospatial(comm, ps$tree))
      custom <- suppressMessages(phylospatial(comm, ps$tree, clade_fun = max))
      expect_equal(custom$data_type, "probability")
      expect_false(isTRUE(all.equal(default$comm[, clade], custom$comm[, clade])))

      # each clade value is the max of its descendant tips
      tc <- custom$comm[, !clade]
      colnames(tc) <- ps$tree$tip.label[ps$tree$edge[!clade, 2]]
      node <- ps$tree$edge[which(clade)[1], 2]
      tips <- ape::extract.clade(ps$tree, node)$tip.label
      expect_equal(custom$comm[, which(clade)[1]], apply(tc[, tips], 1, max))

      # the default function, supplied explicitly, gives the default result
      explicit <- suppressMessages(phylospatial(comm, ps$tree, data_type = "probability",
                                                clade_fun = function(x) 1 - prod(1 - x)))
      expect_equal(explicit$comm, default$comm)

      # randomizations rebuild clade ranges with the custom function
      expect_no_error(ps_rand(custom, fun = "tip_shuffle", n_rand = 2, progress = FALSE))
})
