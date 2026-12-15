
#' Calculate spatial phylogenetic diversity and endemism metrics
#'
#' This function calculates a variety of alpha phylogenetic diversity metrics, including measures of richness,
#' regularity, and divergence. If continuous community data (probabilities or abundances) are provided,
#' they are used in calculations, giving quantitative versions of the classic binary metrics.
#'
#' @param ps phylospatial object (created by \code{phylospatial()} or \code{ps_simulate()}).
#' @param metric Character vector containing the abbreviation for one or more diversity metrics listed in
#'    the details below. Can also specify `"all"` to calculate all available metrics. A small subset of common
#'    measures are selected by default.
#' @param spatial Logical: should the function return a spatial object (TRUE, default) or a matrix (FALSE)?
#'
#' @details The function calculates the following metrics. Endemism-weighted versions of most metrics are
#' available. All metrics are weighted by occurrence probability or abundance, if applicable.
#'
#' **Richness measures:**
#' * **TD**---Terminal Diversity, i.e. richness of terminal taxa (in many cases these are species): \eqn{\sum_{t}{p_t}}
#' * **TE**---Terminal Endemism, i.e. total endemism-weighted diversity of terminal taxa, a.k.a. "weighted endemism": \eqn{\sum_{t}{p_t r_t^{-1}}}
#' * **CD**---Clade Diversity, i.e. richness of taxa at all levels (equivalent to PD on a cladogram): \eqn{\sum_{b}{p_b}}
#' * **CE**---Clade Endemism, i.e. total endemism-weighted diversity of taxa at all levels (equivalent to PE on a cladrogram): \eqn{\sum_{b}{p_b r_b^{-1}}}
#' * **PD**---Phylogenetic Diversity, i.e. total branch length occurring in a site: \eqn{\sum_{b}{L_b p_b}}
#' * **PE**---Phylogenetic Endemism, i.e. endemism-weighted PD: \eqn{\sum_{b}{L_b p_b r_b^{-1}}}
#' * **ShPD**---Shannon Phylogenetic Diversity, a.k.a. "phylogenetic entropy" (this version is the log of the "effective diversity" version based on Hill numbers):
#' \eqn{-\sum_{b}{L_b n_b log(n_b)}}
#' * **ShPE**---Shannon phylogenetic Endemism, an endemism-weighted version of ShPD: \eqn{-\sum_{b}{L_b n_b log(e_b) r_b^{-1}}}
#' * **SiPD**---Simpson Phylogenetic Diversity: \eqn{1 / \sum_{b}{L_b n_b^2}}
#' * **SiPE**---Simpson Phylogenetic Endemism, an endemism-weighted version of SiPD: \eqn{1 / \sum_{b}{L_b r_b^{-1} e_b^2}}
#'
#' **Divergence measures:**
#' * **RPD**---Relative Phylogenetic Diversity, i.e. mean branch segment length (equivalent to PD / CR): \eqn{\sum_{b}{L_b p_b} / \sum_{b}{p_b}}
#' * **RPE**---Relative Phylogenetic Endemism, i.e. mean endemism-weighted branch segment length (equivalent to PE / CE): \eqn{\sum_{b}{L_b p_b r_b^{-1}} / \sum_{b}{p_b r_b^{-1}}}
#' * **MPDT**---Mean Pairwise Distance between Terminals, i.e. the classic MPD metric. This is the average of cophenetic distances, weighted by \eqn{p_t}.
#' * **MPDN**---Mean Pairwise Distance between Nodes, an experimental version of MPD that considers distances between every pair of non-nested clades, putting more weight on deeper branches than does MPDT.
#'    This is the mean of distances between all collateral (non-lineal) node pairs including terminal and internal nodes, weighted by \eqn{p_b}.
#' * Note that divergence can also be assessed by using `ps_rand()` to run null model analyses of richness measures like PD.
#'
#' **Regularity measures**:
#' * **VPDT**---Variance in Pairwise Distances between Terminals, i.e. the classic VPD metric, weighted by \eqn{p_t}.
#' * **VPDN**---Variance in Pairwise Distances between Nodes, i.e. MPDN but variance.
#'
#' In the above equations, \eqn{b} indexes all taxa including terminals and larger clades; \eqn{t} indexes terminals only; \eqn{p_i} is the occurrence value
#' (binary, probability, or abundance) of clade/terminal \eqn{i} in a given community; \eqn{L_b} is the
#' length of the phylogenetic branch segment unique to clade \eqn{b}; and \eqn{r_i} is the range size of clade/terminal \eqn{i}, i.e. the
#' sum of \eqn{p_i} across all sites, weighted by site weights if `ps` has them (see the `site_weight` argument of [phylospatial()]). For Shannon
#' and Simpson indices, only nonzero elements of \eqn{p_b} are used, \eqn{n_b = p_b / \sum_{b}{p_b L_b}}, and \eqn{e_b = p_b / \sum_{b}{p_b L_b r_b^{-1}}}.
#'
#' **Sites of unequal size:** Site weights affect only the endemism metrics, through range size. They are not applied to a site's own
#' values, so like PD, endemism metrics describe the composition of a site rather than its size. To instead get each site's share of the
#' tree's total branch length (the classic interpretation of PE, which sums to the total length of the tree across sites), multiply PE
#' by `ps$site_weight` (expanded to all sites with [ps_expand()]). Note that when sites differ in size, richness measures like TD and PD
#' reflect site size as well as diversity, since larger sites tend to contain more taxa.
#'
#' @return A matrix, `sf` data frame, or `SpatRaster` with a column or layer for each requested diversity metric.
#' @references
#' Faith, D. P. (1992). Conservation evaluation and phylogenetic diversity. Biological Conservation, 61(1), 1-10.
#'
#' Laffan, S. W., & Crisp, M. D. (2003). Assessing endemism at multiple spatial scales, with an example from the Australian vascular flora.
#' Journal of Biogeography, 30(4), 511-520.
#'
#' Rosauer, D. A. N., Laffan, S. W., Crisp, M. D., Donnellan, S. C., & Cook, L. G. (2009). Phylogenetic endemism:
#' a new approach for identifying geographical concentrations of evolutionary history. Molecular Ecology, 18(19), 4061-4072.
#'
#' Allen, B., Kon, M., & Bar-Yam, Y. (2009). A new phylogenetic diversity measure generalizing the Shannon index and its
#' application to phyllostomid bats. The American Naturalist, 174(2), 236-243.
#'
#' Chao, A., Chiu, C. H., & Jost, L. (2010). Phylogenetic diversity measures based on Hill numbers. Philosophical Transactions
#' of the Royal Society B: Biological Sciences, 365(1558), 3599-3609.
#'
#' Mishler, B. D., Knerr, N., González-Orozco, C. E., Thornhill, A. H., Laffan, S. W., & Miller, J. T. (2014).
#' Phylogenetic measures of biodiversity and neo-and paleo-endemism in Australian Acacia. Nature Communications, 5(1), 4473.
#'
#' Tucker, C. M., Cadotte, M. W., Davies, T. J., et al. (2016) A guide to phylogenetic metrics for conservation, community
#' ecology and macroecology. Biological Reviews, 92(2), 698-715.
#'
#' Kling, M. M., Mishler, B. D., Thornhill, A. H., Baldwin, B. G., & Ackerly, D. D. (2019). Facets of phylodiversity: evolutionary
#' diversification, divergence and survival as conservation targets. Philosophical Transactions of the Royal Society B, 374(1763), 20170397.
#'
#' @examples
#' ps <- ps_simulate()
#' div <- ps_diversity(ps)
#' terra::plot(div)
#'
##' @export
ps_diversity <- function(ps, metric = c("PD", "PE", "CE", "RPE"), spatial = TRUE) {

      enforce_ps(ps)
      if (any(metric == "all")) metric <- metrics()
      match.arg(metric, metrics(), several.ok = TRUE)

      d <- ps_diversity_internal(ps, metric = metric)

      # expand to full extent and optionally spatialize
      ps_expand(ps, d, spatial = spatial && !is.null(ps$spatial))
}


# Internal version of ps_diversity that returns occupied-only results (no expansion).
# Used by ps_rand to avoid repeated expand/contract cycles in the inner loop,
# and by ps_diversity itself as the core computation engine.
ps_diversity_internal <- function(ps, metric) {
      tree <- ps$tree
      comm <- ps$comm
      if(is_sparse(comm)){
            dense_metrics <- setdiff(metric, sparse_metrics())
            if(length(dense_metrics) > 0) comm <- as_dense(comm, paste0("Calculating ", paste(dense_metrics, collapse = ", ")))
      }
      L <- tree$edge.length
      L[L == Inf] <- max(L[L != Inf])
      tips <- tip_indices(tree)

      # Precompute range sizes once if any endemism metric requested
      if (any(grepl("E", metric))) {
            R <- range_sizes(comm, ps$site_weight)
            invR <- 1 / R
            invR[!is.finite(invR)] <- 0
      }

      # Precompute pairwise distances only if needed
      # (distances between terminals are put in the same order as the terminal columns of `comm`, i.e. edge order)
      if (any(c("MPDT", "VPDT") %in% metric)) tdist <- ape::cophenetic.phylo(tree)[tree$edge[tips, 2], tree$edge[tips, 2]]
      if (any(c("MPDN", "VPDN") %in% metric)) ndist <- clade_dist(tree)

      n <- nrow(comm)
      d <- matrix(NA_real_, n, length(metric))
      colnames(d) <- metric

      for (i in seq_along(metric)) {
            m <- metric[i]
            d[, i] <- switch(m,
                             # === VECTORIZED (fast) ===
                             "TD"  = rowSums(comm[, tips, drop = FALSE], na.rm = TRUE),
                             "TE"  = as.vector(comm[, tips, drop = FALSE] %*% invR[tips]),
                             "CD"  = rowSums(comm, na.rm = TRUE),
                             "CE"  = as.vector(comm %*% invR),
                             "PD"  = as.vector(comm %*% L),
                             "PE"  = as.vector(comm %*% (L * invR)),
                             "RPD" = as.vector(comm %*% L) / rowSums(comm, na.rm = TRUE),
                             "RPE" = as.vector(comm %*% (L * invR)) / as.vector(comm %*% invR),

                             # === ROW-WISE (these need per-row normalization) ===
                             "ShPD" = apply(comm, 1, function(p) {
                                   p[p == 0] <- NA
                                   n <- p / sum(p * L, na.rm = TRUE)
                                   -sum(L * n * log(n), na.rm = TRUE)
                             }),
                             "ShPE" = apply(comm, 1, function(p) {
                                   p[p == 0] <- NA
                                   e <- p / sum(p * L * invR, na.rm = TRUE)
                                   -sum(L * e * log(e) * invR, na.rm = TRUE)
                             }),
                             "SiPD" = apply(comm, 1, function(p) {
                                   p[p == 0] <- NA
                                   n <- p / sum(p * L, na.rm = TRUE)
                                   1 / sum(L * n^2, na.rm = TRUE)
                             }),
                             "SiPE" = apply(comm, 1, function(p) {
                                   p[p == 0] <- NA
                                   e <- p / sum(p * L * invR, na.rm = TRUE)
                                   1 / sum(L * invR * e^2, na.rm = TRUE)
                             }),

                             # === PAIRWISE DISTANCE (expensive) ===
                             "MPDT" = mpd_weighted_rows(comm[, tips, drop = FALSE], tdist),
                             "MPDN" = mpd_weighted_rows(comm, ndist),
                             "VPDT" = mpd_weighted_rows(comm[, tips, drop = FALSE], tdist, variance = TRUE),
                             "VPDN" = mpd_weighted_rows(comm, ndist, variance = TRUE)
            )
      }
      d
}


# metrics that can be calculated directly from sparse community data
sparse_metrics <- function() c("TD", "TE", "CD", "CE", "PD", "PE", "RPD", "RPE")


metrics <- function() c("TD", "TE", "CD", "CE", "PD", "PE", "RPD", "RPE",
                        "ShPD", "ShPE", "SiPD", "SiPE",
                        "MPDT", "MPDN", "VPDT", "VPDN")


# weighted mean (or variance) in pairwise distances
# Abundance-weighted mean (or variance) of pairwise distances for every row (site) of community matrix `comm`,
# using matrix products rather than a loop over sites. For each site, each pair of lineages i < j is weighted by
# w_i * w_j, and pairs with non-finite distances or weights are excluded; this gives the same results as
# `mpd_weighted()` applied to each row, up to floating-point rounding.
mpd_weighted_rows <- function(comm, x, variance = FALSE){
      comm[is.na(comm)] <- 0 # (pairs with NA weights are excluded, which is equivalent to giving them zero weight)
      keep <- upper.tri(x) & is.finite(x) # pairs i < j with finite distances
      x[!keep] <- 0
      w_sum <- rowSums((comm %*% keep) * comm) # sum of pair weights
      m <- rowSums((comm %*% x) * comm) / w_sum
      if(variance) m <- pmax(rowSums((comm %*% x^2) * comm) / w_sum - m^2, 0) # (pmax guards against rounding below 0)
      m
}


mpd_weighted <- function(x, w, variance = FALSE){
      w <- outer(w, w)
      i <- upper.tri(w) & is.finite(x * w)
      w <- w[i]
      m <- sum(x[i] * w) / sum(w)
      if(variance) m <- sum(w * (x[i] - m)^2) / sum(w)
      m
}
