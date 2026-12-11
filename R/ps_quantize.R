#' Stratified randomization of a phylospatial object
#'
#' Generates a randomized version of a phylospatial object by extracting the
#' tip community matrix, permuting it using `nullcat::quantize()`, and rebuilding
#' the phylospatial object using the permuted tip matrix.
#'
#' The nullcat \link[nullcat]{quantize} routine involves three steps: converting a
#' quantitative matrix to categorical strata, permuting the resulting categorical
#' matrix using one of several categorical null model algorithms, and mapping the
#' randomized categories back to quantitative values. Supply arguments via \code{...}
#' to control options for each of these stages.
#'
#' For repeated randomizations to generate a null distribution, it is more efficient
#' to use \code{ps_rand(fun = "quantize")}, which is structured to avoid unnecessarily
#' recomputing overhead that is shared across randomizations.
#'
#' @param ps Object of class `phylospatial`
#' @param site_groups Optional vector giving each site's group, so that sites are randomized
#'    independently within groups. One element per site (as for `site_weight` in [phylospatial()])
#'    or per occupied site. See [ps_rand()] for details.
#' @param wt_row,wt_col No longer supported, and must be `NULL` (the default); supplying
#'    a weight matrix gives an error. Use `site_groups` instead. See [ps_rand()] for details.
#' @param ... Additional arguments passed to \link[nullcat]{quantize}, such as `method`,
#'    `n_strata`, `transform`, `fixed`, `n_iter`, etc.
#' @return A randomized version of `ps`. If `ps` stores its community data as a sparse matrix (see the `sparse` argument
#'    to [phylospatial()]), so does the result; the terminal taxon community matrix is converted to a dense matrix for
#'    randomization, subject to the size limit described there.
#' @seealso [ps_rand()]
#' @examples
#' \donttest{
#' if (requireNamespace("nullcat", quietly = TRUE)) {
#'   ps <- ps_simulate(data_type = "prob")
#'   ps_rand <- ps_quantize(ps, n_strata = 4,
#'     n_iter = 1000,
#'     method = "curvecat", fixed = "cell")
#' }
#' }
#' @export
ps_quantize <- function(ps, site_groups = NULL, wt_row = NULL, wt_col = NULL, ...) {

      enforce_ps(ps)
      check_no_weights(wt_row, wt_col)
      site_groups <- prep_site_groups(ps, site_groups, allow_matrix = FALSE)

      if(ps$data_type == "binary"){
            dots <- list(...)
            msg <- "`quantize` is designed for quantitative data; if binary data are used, `n_strata` must be 2."
            if(! "n_strata" %in% names(dots)) stop(msg)
            if(dots$n_strata != 2) stop(msg)
      }

      phy <- ps$tree
      sparse <- is_sparse(ps$comm)

      # comm is already occupied-only; get tip community matrix (dense, for randomization)
      tip_comm <- as_dense(ps$comm[, tip_indices(phy), drop = FALSE], "`ps_quantize()`")
      colnames(tip_comm) <- phy$tip.label

      # randomize the occupied-only tip matrix
      tip_comm_rand <- quantize(tip_comm, row_groups = site_groups, ...)
      rm(tip_comm)

      # expand back to full extent for phylospatial constructor
      if(sparse){
            r <- methods::as(as_sparse(tip_comm_rand), "TsparseMatrix")
            tip_comm_full <- sparseMatrix(i = ps$occupied[r@i + 1L], j = r@j + 1L, x = r@x,
                                          dims = c(ps$n_sites, ncol(r)), dimnames = list(NULL, colnames(tip_comm_rand)))
      }else{
            tip_comm_full <- matrix(0, ps$n_sites, ncol(tip_comm_rand))
            colnames(tip_comm_full) <- colnames(tip_comm_rand)
            tip_comm_full[ps$occupied, ] <- tip_comm_rand
      }
      rm(tip_comm_rand)

      # site weights, expanded to all sites (only values for occupied sites are used)
      site_weight <- NULL
      if(!is.null(ps$site_weight)){
            site_weight <- rep(NA_real_, ps$n_sites)
            site_weight[ps$occupied] <- ps$site_weight
      }

      # (the tree is already rescaled, and rescaling it again by the same method leaves it unchanged)
      phylospatial(tip_comm_full, phy, check = FALSE,
                   data_type = ps$data_type,
                   clade_fun = ps$clade_fun,
                   spatial = ps$spatial,
                   rescale = ps$rescale,
                   site_weight = site_weight,
                   sparse = sparse)
}


#' Stratified randomization of community matrix
#'
#' This is a simple wrapper around `nullcat::quantize()`, included in
#' `phylospatial` mainly for backward compatibility.
#'
#' The nullcat \link[nullcat]{quantize} routine involves three steps: converting a
#' quantitative matrix to categorical strata, permuting the resulting categorical
#' matrix using one of several categorical null model algorithms, and mapping the
#' randomized categories back to quantitative values. Supply arguments via \code{...}
#' to control options for each of these stages.
#'
#' @param x Community matrix with species in rows, sites in columns,
#'   and nonnegative quantities in cells.
#' @param ... Additional arguments passed to `nullcat::quantize()`.
#' @return A randomized version of \code{x}.
#' @examples
#' \donttest{
#' if (requireNamespace("nullcat", quietly = TRUE)) {
#'       # example quantitative community matrix
#'       comm <- matrix(runif(2500), 50)
#'
#'       # examples of different quantize usage
#'       rand <- quantize(comm)
#'       rand <- quantize(comm, n_strata = 4, transform = sqrt, fixed = "row")
#'       rand <- quantize(comm, method = "swapcat", n_iter = 500)
#' }
#' }
#' @export
quantize <- function(x = NULL, ...) {
      if (!requireNamespace("nullcat", quietly = TRUE)) {
            stop("Package 'nullcat' is required for this function.", call. = FALSE)
      }
      nullcat::quantize(x = x, ...)
}
