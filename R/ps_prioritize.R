#' Calculate taxon conservation benefit
#'
#' Nonlinear function that converts proportion of range conserved into conservation "benefit."
#'
#' @param x Fraction of taxon range protected (value between 0 and 1).
#' @param lambda Shape parameter.
#'
#' @return Value between 0 and 1.
#' @export
benefit <- function(x, lambda = 1){
      lambda <- 2^lambda
      (1-(1-pmin(x, 1))^lambda)^(1/lambda)
      # (pmin needed in cases where numerical rounding results in values slightly >1)
}


#' Plot alternative lambda values
#'
#' Show a plot illustrating alternative values for the `lambda` parameter in \link{ps_prioritize}. Lambda determines the shape of
#' the "benefit" function that determines the conservation value of protecting a given proportion of the geographic range of a
#' species or clade. Positive values place a higher priority on protecting additional populations of largely unprotected taxa,
#' whereas negative values place a higher priority on protecting additional populations of relatively well-protected taxa. The
#' default value used by \link{ps_prioritize} is 1.
#'
#' @param lambda A vector of lambda values to plot
#' @return Plots a figure
#' @examples
#' plot_lambda()
#' plot_lambda(seq(0, 3, .1))
#'
#' @export
plot_lambda <- function(lambda = c(-1, -.5, 0, .5, 2, 1)){
      x <- seq(0, 1, .01)
      d <- sapply(lambda, function(l) benefit(x, lambda = l))
      graphics::matplot(x, d, type = "l", lty = 1, col = 1:ncol(d),
                        xlab = "proportion of taxon range protected",
                        ylab = "conservation benefit",
                        main = "Examples of how `labmda` affects\nthe conservation benefit function")
      graphics::legend("bottomright", legend = lambda,
                       col = 1:ncol(d), pch = 1, title = "lambda")
}


#' Phylogenetic conservation prioritization
#'
#' Create a ranking of conservation priorities using optimal or probabilistic forward stepwise selection. Prioritization accounts for
#' the occurrence quantities for all lineages present in the site, including terminal taxa and larger clades; the evolutionary branch
#' lengths of these lineages on the phylogeny, which represent their unique evolutionary heritage; the impact that protecting the site
#' would have on these lineages' range-wide protection levels; the compositional complementarity between the site, other high-priority
#' sites, and existing protected areas; the site's initial protection level; the relative cost of protecting the site; and a free
#' parameter "lambda" determining the shape of the conservation benefit function.
#'
#' @param ps phylospatial object.
#' @param init Optional numeric vector or spatial object giving the starting protection status of each site across the study area.
#'    Values should be between 0 and 1 and represent the existing level of conservation effectiveness in each site. If this argument
#'    is not specified, it is assumed that no existing reserves are present.
#' @param cost Optional numeric vector or spatial object giving the relative cost of protecting each site. Values should be positive,
#'    with greater values indicating higher cost of conserving a site. If this argument is not specified, cost is assumed to be uniform
#'    across sites.
#' @param lambda Shape parameter for taxon conservation benefit function. This can be any real number. Positive values, such as the default
#'    value \code{1}, place higher priority on conserving the first part of the range of a given species or clade, while negative values
#'    (which are not typically used) place higher priority on fully protecting the most important taxa (those with small ranges and long branches)
#'    rather than partially protecting all taxa. See the function \link{plot_lambda} for an illustration of alternative `lambda` values.
#' @param protection Degree of protection of proposed new reserves (number between 0 and 1, with same meaning as \code{init}).
#' @param max_iter Integer giving max number of iterations to perform before stopping, i.e. max number of sites to rank.
#' @param method Procedure for selecting which site to add to the reserve network at each iteration:
#'  \itemize{
#'    \item "optimal": The default, this selects the site with the highest marginal value at each iteration. This is a
#'    optimal approach that gives the same result each time.
#'    \item "probable": This option selects a site randomly, with selection probabilities calculated as a function of sites' marginal values. This
#'    approach gives a different prioritization ranking each time an optimization is performed, so \code{n_reps} optimizations are performed,
#'    and ranks for each site are summarized across repetitions.
#' }
#' @param trans A function that transforms marginal values into relative selection probabilities; only used if `method = "probable"`.
#'    The function should take a vector of positive numbers representing marginal values and return an equal-length vector of positive numbers
#'    representing a site's relative likelihood of being selected. The default function returns the marginal value if a site is in the top 25
#'    highest-value sites, and zero otherwise.
#' @param n_reps Number of random repetitions to do; only used if `method = "probable"`. Depending on the data set, a large number of reps
#'    (more than the default of 100) may be needed in order to achieve a stable result. This may be a computational barrier for large data
#'    sets; multicore processing via \code{n_cores} can help.
#' @param n_cores Number of compute cores to use for parallel processing; only used if `method = "probable"`.
#' @param summarize Logical: should summary statistics across reps (TRUE, default) or the reps themselves (FALSE) be returned? Only relevant
#'    if `method = "probable"`.
#' @param spatial Logical: should the function return a spatial object (TRUE, default) or a matrix (FALSE)?
#' @param progress Logical: should a progress bar be displayed?
#' @details This function uses the forward stepwise selection algorithm of Kling et al. (2019) to generate a ranked conservation prioritization.
#'    Prioritization begins with the starting protected lands network identified in `init`, if provided. At each iteration, the marginal
#'    conservation value of fully protecting each site is calculated, and a site is selected to be added to the reserve network. Selection can
#'    happen either in an "optimal" or "probable" fashion as described under the `method` argument. This process is repeated until all sites
#'    are fully protected or until \code{max_iter} has been reached, with sites selected early in the process considered higher conservation
#'    priorities.
#'
#'    A site's contribution to protecting a lineage depends on the share of the lineage's range found in the site. If `ps` has site
#'    weights (see the `site_weight` argument of [phylospatial()]), these shares account for them, so that sites with larger weights
#'    hold larger shares of the ranges of the taxa that occur there. Otherwise, all sites are weighted equally.
#'
#'    The benefit of the probabilistic approach is that it relaxes the potentially unrealistic assumption that protected land will actually be
#'    added in the optimal order. Since the algorithm avoids compositional redundancy between high-priority sites, the optimal approach will
#'    never place high priority on a site that has high marginal value but is redundant with a slightly higher-value site, whereas the
#'    probabilistic approach will select them at similar frequencies (though never in the same randomized run).
#'
#'    Every time a new site is protected as the algorithm progresses, it changes the marginal conservation value of the other sites. Marginal
#'    value is the increase in conservation benefit that would arise from fully protecting a given site, divided by the cost of protecting the
#'    site. This is calculated as a function of the site's current protection level, the quantitative presence probability or abundance of all
#'    terminal taxa and larger clades present in the site, their evolutionary branch lengths on the phylogeny, the impact that protecting the
#'    site would have on their range-wide protection levels, and the free parameter `lambda`. `lambda` determines the relative importance of
#'    protecting a small portion of every taxon's range, versus fully protecting the ranges of more valuable taxa (those with longer
#'    evolutionary branches and smaller geographic ranges).
#'
#'    With `method = "optimal"` and `lambda >= 0`, rankings are computed using a "lazy greedy" algorithm (Minoux 1978)
#'    implemented in C++. In these cases the benefit function is concave, so protecting a site can only reduce the
#'    marginal values of other sites, and sites whose previously computed marginal values are lower than the current best
#'    site's value don't need to be re-evaluated. This gives the same ranking as evaluating every site at every iteration,
#'    but is much faster, making optimal prioritization feasible for data sets with very large numbers of sites. Other
#'    settings evaluate every site at every iteration. Note that once nearly all lineages are fully protected, the remaining
#'    marginal values can be so small that floating-point rounding determines the order in which the remaining sites are
#'    ranked; the ranking of these sites is effectively arbitrary.
#' @seealso [ps_performance()] for performance curves; [benefit()] and [plot_lambda()] for the benefit function; [ps_prioritizr()] for
#'    conservation optimization with the prioritizr package.
#' @references Kling, M. M., Mishler, B. D., Thornhill, A. H., Baldwin, B. G., & Ackerly, D. D. (2019). Facets of phylodiversity: evolutionary
#'    diversification, divergence and survival as conservation targets. Philosophical Transactions of the Royal Society B, 374(1763), 20170397.
#'
#'    Minoux, M. (1978). Accelerated greedy algorithms for maximizing submodular set functions. In J. Stoer (Ed.), Optimization
#'    Techniques (pp. 234-243). Springer.
#' @return Matrix or spatial object containing a ranking of conservation priorities. Lower rank values represent higher
#'    conservation priorities. Sites that were never selected (because they ranked lower than `max_iter`, or because their
#'    `init` value was already at or above `protection`) have a rank value equal to the number of occupied sites in the data
#'    set (i.e. the lowest possible priority). Unoccupied sites are `NA`.
#'  \describe{
#'    \item{If `method = "optimal"`. }{the result contains a single variable "priority" containing the ranking.}
#'    \item{If `method = "probable"` and `summarize = TRUE`, }{the "priority" variable gives the average rank across reps,
#'    variables labeled "pctX" give the Xth percentile of the rank distribution for each site, variables labeled "topX"
#'    give the proportion of reps in which a site was in the top X highest-priority sites, and variables labeled "treX" give
#'    a ratio representing "topX" relative to the null expectation of how often "topX" should occur by chance alone.}
#'    \item{If `method = "probable"` and `summarize = FALSE`, }{the result contains the full set of `n_reps` solutions
#'    (variables "rep1", "rep2", etc.), each representing a ranking, with low values representing higher priorities. }
#' }
#'    The result also carries an attribute, `"prioritization"`, recording the settings, inputs, and raw rankings used in the
#'    prioritization. This is used by [ps_performance()] to compute performance curves. The attribute is not preserved if the
#'    result is written to file.
#' @examples
#' \donttest{
#' # simulate a toy `phylospatial` data set
#' set.seed(123)
#' ps <- ps_simulate()
#'
#' # basic prioritization
#' p <- ps_prioritize(ps)
#'
#' # specifying locations of initial protected areas
#' # (can be binary, or can be continuous values between 0 and 1)
#' # here we'll create an `init` raster with arbitrary values ranging from 0-1,
#' # using the reference raster layer that's part of our `phylospatial` object
#' protected <- terra::setValues(ps$spatial, seq(0, 1, length.out = 400))
#' cost <- terra::setValues(ps$spatial, rep(seq(100, 20, length.out = 20), 20))
#' p <- ps_prioritize(ps, init = protected, cost = cost)
#'
#' # using probabilistic prioritization
#' p <- ps_prioritize(ps, init = protected, cost = cost,
#'       method = "prob", n_reps = 1000, max_iter = 10)
#' terra::plot(p$top10)
#' }
#' @export
ps_prioritize <- function(ps,
                          init = NULL,
                          cost = NULL,
                          lambda = 1,
                          protection = 1,
                          max_iter = NULL,
                          method = c("optimal", "probable"),
                          trans = function(x) replace(x, which(rank(-x) > 25), 0),
                          n_reps = 100, n_cores = 1, summarize = TRUE,
                          spatial = TRUE,
                          progress = interactive()){

      method <- match.arg(method)
      enforce_ps(ps)
      if(lambda < 0) warning("choosing a negative value for `lambda` is not generally recommended.")

      e <- edge_weights(ps)
      inputs <- prioritize_inputs(ps, init, cost)
      p <- inputs$init
      cost <- inputs$cost

      n_occ <- nrow(ps$comm)
      n_iter <- ifelse(is.null(max_iter), n_occ, min(max_iter, n_occ))

      # Optimal selection with a concave benefit function (lambda >= 0) uses the much faster lazy-greedy algorithm
      # in `prioritize_lazy()`, which gives the same rankings; other cases evaluate every site at every step.
      lazy <- method == "optimal" && lambda >= 0

      # For the full-evaluation algorithm: an edge x site matrix of each site's share of each edge's range, so that
      # each site's nonzero edges are contiguous. Protecting a site changes the protection of only these edges.
      tm <- if(lazy) NULL else range_fractions_t(ps)

      # Returns an integer ranking of occupied sites, with NA for sites not selected
      ranks <- function(progress = TRUE){
            p_local <- p
            y <- rep(NA_integer_, n_occ)
            b <- as.vector(tm %*% p_local) # protection of each edge's range

            if(progress) pb <- utils::txtProgressBar(min = 0, max = n_iter,
                                                     initial = 0, style = 3)
            for(i in seq_len(n_iter)){
                  if(progress) utils::setTxtProgressBar(pb, i)

                  # Marginal value per site: the gain from protecting that site, divided by its cost
                  # (computed in C++; NA for sites already at or above `protection`)
                  delta_p <- protection - p_local
                  mv <- site_values_cpp(tm@p, tm@i, tm@x, e, b, delta_p, cost, lambda)

                  if(all(is.na(mv))) break

                  if(method == "optimal"){
                        sel <- which.max(mv)
                  }else{
                        probs <- trans(mv)
                        probs[is.na(probs)] <- 0
                        if(sum(probs) == 0) break
                        sel <- sample(length(probs), 1, prob = probs)
                  }

                  r <- seq.int(tm@p[sel] + 1L, length.out = tm@p[sel + 1L] - tm@p[sel])
                  k <- tm@i[r] + 1L
                  b[k] <- b[k] + tm@x[r] * delta_p[sel]
                  p_local[sel] <- protection
                  y[sel] <- i
            }
            if(progress) close(pb)
            return(y)
      }

      if(lazy){
            all_ranks <- matrix(prioritize_lazy(ps, e, p, cost, lambda, protection, n_iter, progress), ncol = 1)
            result <- fill_unranked(all_ranks, n_occ)
            colnames(result) <- "priority"
      }else if(method == "optimal"){
            all_ranks <- matrix(ranks(progress = progress), ncol = 1)
            result <- fill_unranked(all_ranks, n_occ)
            colnames(result) <- "priority"
      }else{
            # probabilistic: multiple reps
            all_ranks <- matrix(NA_integer_, n_occ, n_reps)
            if(n_cores == 1){
                  for(rep in 1:n_reps){
                        all_ranks[, rep] <- ranks(progress = FALSE)
                  }
            }else{
                  if (!requireNamespace("furrr", quietly = TRUE)) {
                        stop("To use `n_cores` greater than 1, package `furrr` must be installed.", call. = FALSE)
                  }
                  plan <- future::plan()
                  future::plan(future::multisession, workers = n_cores)
                  rnd <- furrr::future_map(
                        1:n_reps,
                        function(i) ranks(progress = FALSE),
                        .progress = progress,
                        .options = furrr::furrr_options(seed = TRUE)
                  )
                  future::plan(plan)
                  for(i in 1:n_reps) all_ranks[, i] <- rnd[[i]]
            }

            # unselected sites are assigned the lowest possible priority
            filled <- fill_unranked(all_ranks, n_occ)

            if(summarize){
                  result <- matrix(rowMeans(filled), ncol = 1)
                  colnames(result) <- "priority"

                  # Add summary columns
                  for(pct in prioritize_pcts){
                        q <- apply(filled, 1, stats::quantile, probs = pct/100)
                        result <- cbind(result, q)
                        colnames(result)[ncol(result)] <- paste0("pct", pct)
                  }
                  for(top_n in c(10, 25, 50)){
                        top_prop <- rowMeans(!is.na(all_ranks) & all_ranks <= top_n)
                        tre <- top_prop / (top_n / n_occ)
                        result <- cbind(result, top_prop, tre)
                        colnames(result)[(ncol(result)-1):ncol(result)] <- c(paste0("top", top_n), paste0("tre", top_n))
                  }
            }else{
                  result <- filled
                  colnames(result) <- paste0("rep", seq_len(n_reps))
            }
      }

      # expand to full extent
      if(spatial & !is.null(ps$spatial)){
            result <- ps_expand(ps, result, spatial = TRUE)
      } else {
            result <- ps_expand(ps, result, spatial = FALSE)
      }

      # metadata used by `ps_performance()`
      attr(result, "prioritization") <- list(
            method = method,
            summarize = method == "probable" && summarize,
            lambda = lambda,
            protection = protection,
            max_iter = max_iter,
            init = p,
            cost = cost,
            ranks = all_ranks,
            fingerprint = ps_fingerprint(ps)
      )

      result
}


# ---- Internal prioritization helpers ----

# percentiles used to summarize probabilistic prioritizations and their performance curves
prioritize_pcts <- c(5, 25, 50, 75, 95)

# evolutionary value of each edge, as a fraction of total tree length
edge_weights <- function(ps){
      ps$tree$edge.length / sum(ps$tree$edge.length)
}

# Optimal prioritization ranks for lambda >= 0, via the lazy-greedy algorithm in src/prioritize.cpp. Returns an integer
# ranking of occupied sites, with NA for sites not selected.
prioritize_lazy <- function(ps, e, init, cost, lambda, protection, n_iter, progress = FALSE){
      tm <- range_fractions_t(ps)
      b0 <- as.vector(tm %*% init)
      if(progress){
            pb <- utils::txtProgressBar(min = 0, max = n_iter, initial = 0, style = 3)
            on.exit(close(pb))
            tick <- function(i) utils::setTxtProgressBar(pb, i)
      }else{
            tick <- function(i) NULL
      }
      prioritize_lazy_cpp(tm@p, tm@i, tm@x, e, b0, protection - init, cost, lambda, n_iter, progress, tick)
}


# Transpose of `range_fractions(ps)` (an edge x occupied-site sparse matrix), built directly so that the
# untransposed matrix is never held in memory. Uses the same arithmetic as `range_fractions()`.
range_fractions_t <- function(ps){
      comm <- ps$comm
      if(!is.null(ps$site_weight)) comm <- comm * ps$site_weight
      cs <- colSums(comm, na.rm = TRUE)
      sparse <- is_sparse(comm)
      tm <- t(as_sparse(comm))
      rm(comm)
      edge <- tm@i + 1L
      tm@x <- if(sparse) tm@x * (1 / pmax(cs, .Machine$double.xmin))[edge] else tm@x / cs[edge]
      tm <- drop0(tm) # (in case any nonzero values underflow to zero)
      dimnames(tm) <- NULL
      tm
}


# occupied-site x edge matrix giving the fraction of each taxon's range in each site
# (accounting for site weights, so that larger-weighted sites hold larger fractions)
range_fractions <- function(ps){
      comm <- ps$comm
      if(!is.null(ps$site_weight)) comm <- comm * ps$site_weight
      if(is_sparse(comm)){
            # (sparse matrices contain no NAs, and columns with no occurrences have no nonzero values to divide)
            m <- comm %*% Matrix::Diagonal(x = 1 / pmax(colSums(comm), .Machine$double.xmin))
            dimnames(m) <- dimnames(comm)
            return(m)
      }
      m <- t(t(comm) / colSums(comm, na.rm = TRUE))
      m[!is.finite(m)] <- 0
      m
}

# get a vector of per-site values from a numeric vector, single-layer SpatRaster, or sf object
# (for sf, the first non-geometry variable is used)
site_values <- function(x){
      if(inherits(x, "sf")) return(sf::st_drop_geometry(x)[[1]])
      as.vector(x[])
}

# extract and validate `init` and `cost` values for occupied sites
prioritize_inputs <- function(ps, init, cost){
      occ <- ps$occupied
      n_occ <- nrow(ps$comm)

      if(is.null(init)){
            p <- rep(0, n_occ)
      }else{
            p <- site_values(init)[occ]
            stopifnot("`init` may not contain NA values, or values outside the 0-1 range, for sites that contain taxa." =
                            all(is.finite(p)) & min(p) >= 0 & max(p) <= 1)
      }

      if(is.null(cost)){
            cost <- rep(1, n_occ)
      }else{
            cost <- site_values(cost)[occ]
            stopifnot("`cost` may only contain finite, nonnegative values for sites that contain taxa." =
                            all(is.finite(cost)) & min(cost) >= 0)
      }

      list(init = as.vector(p), cost = as.vector(cost))
}

# assign the lowest possible priority to sites that were never selected
fill_unranked <- function(x, n){
      x[is.na(x)] <- n
      x
}

# summary values used to confirm that `ps_performance()` receives the data set used for prioritization
ps_fingerprint <- function(ps){
      fp <- c(n_sites = ps$n_sites,
              n_occupied = nrow(ps$comm),
              n_edges = ncol(ps$comm),
              comm_sum = sum(ps$comm, na.rm = TRUE))
      # (only added when weights are present, so unweighted fingerprints match those from earlier versions)
      if(!is.null(ps$site_weight)) fp <- c(fp, weighted_comm_sum = sum(ps$comm * ps$site_weight, na.rm = TRUE))
      fp
}
