
test_that("utilities run without error on example data", {

      mr <- ps_simulate(spatial_type = "rast")
      mp <- moss("poly")

      expect_no_error(ps_get_comm(mr))
      expect_no_error(ps_get_comm(mp))
      expect_no_error(ps_get_comm(mr, tips_only = FALSE, spatial = FALSE))

      # ps$comm is occupied-only; expand before passing to to_spatial
      expect_no_error(to_spatial(ps_expand(mr, mr$comm), mr$spatial))
      expect_no_error(to_spatial(ps_expand(mp, mp$comm), mp$spatial))

      # ps_expand with spatial=TRUE should also work
      expect_no_error(ps_expand(mr, mr$comm, spatial = TRUE))
      expect_no_error(ps_expand(mp, mp$comm, spatial = TRUE))
})


test_that("clade ranges built from child clades match those computed from all descendant tips", {
      set.seed(1)
      trees <- list(ape::rtree(30), ape::rcoal(25),
                    ape::di2multi(ape::rtree(40), tol = .3)) # with polytomies
      for(tree in trees){
            tree <- ape::reorder.phylo(tree)
            nt <- length(tree$tip.label)
            ns <- 15
            comms <- list(binary = matrix(stats::rbinom(ns * nt, 1, .3), ns),
                          probability = matrix(stats::runif(ns * nt)^3, ns),
                          abundance = matrix(stats::rpois(ns * nt, 2), ns))
            comms$probability[1, 1] <- 1 # certain presence
            for(type in names(comms)){
                  tc <- comms[[type]]
                  colnames(tc) <- tree$tip.label
                  fun <- get_clade_fun(type)
                  built <- build_tree_ranges(tree, tc, fun, type)

                  # brute force: apply the clade function to all descendant tips of each edge
                  ref <- sapply(tree$edge[, 2], function(node){
                        tips <- if(node <= nt) tree$tip.label[node] else ape::extract.clade(tree, node)$tip.label
                        apply(tc[, tips, drop = FALSE], 1, fun)
                  })
                  expect_equal(unname(built), unname(ref), tolerance = 1e-12)
            }
      }
})


test_that("NA values propagate to the clades containing them, and no others", {
      tree <- ape::reorder.phylo(ape::read.tree(text = "((A:1,B:1):1,(C:1,D:1):1);"))
      tc <- matrix(c(.5, NA, .2, .1,
                     .5, .4, .2, .1), 2, byrow = TRUE, dimnames = list(NULL, c("A", "B", "C", "D")))
      for(type in c("probability", "abundance")){
            x <- if(type == "abundance") tc * 10 else tc
            r <- build_tree_ranges(tree, x, get_clade_fun(type), type)
            ab <- which(tree$edge[, 2] == ape::getMRCA(tree, c("A", "B")))
            cd <- which(tree$edge[, 2] == ape::getMRCA(tree, c("C", "D")))
            expect_true(is.na(r[1, ab]))
            expect_false(is.na(r[1, cd]))
            expect_false(anyNA(r[2, ]))
      }
})
