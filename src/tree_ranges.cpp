#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// Fill in the clade columns of a dense community matrix (sites x edges) from the columns of each clade's children,
// for `build_tree_ranges()`. `comm` is modified in place: its terminal columns must already be filled in.
//
// post_edges: 0-based indices of internal edges, in postorder (children before parents).
// child_start, child_idx: the 0-based child edges of post_edges[t] are child_idx[child_start[t]:(child_start[t + 1] - 1)].
// type: 0 = binary (1 if any child > 0), 1 = probability (1 - prod(1 - x)), 2 = abundance (sum).
// Sums use long double accumulators, as R's rowSums() does, so results match the R implementation. NA in any child
// gives NA.
// [[Rcpp::export]]
void build_clades_dense_cpp(NumericMatrix comm, IntegerVector post_edges, IntegerVector child_start,
                            IntegerVector child_idx, int type) {
      const R_xlen_t n = comm.nrow();
      std::vector<long double> acc(n);
      for (R_xlen_t t = 0; t < post_edges.size(); t++) {
            if (t % 256 == 0) checkUserInterrupt();
            std::fill(acc.begin(), acc.end(), 0.0L);
            for (int c = child_start[t]; c < child_start[t + 1]; c++) {
                  const double* x = &comm(0, child_idx[c]);
                  if (type == 1) {
                        for (R_xlen_t s = 0; s < n; s++) acc[s] += std::log1p(-x[s]);
                  } else {
                        for (R_xlen_t s = 0; s < n; s++) acc[s] += x[s];
                  }
            }
            double* out = &comm(0, post_edges[t]);
            for (R_xlen_t s = 0; s < n; s++) {
                  const double a = (double) acc[s];
                  if (ISNAN(a)) out[s] = NA_REAL;
                  else if (type == 0) out[s] = a > 0 ? 1.0 : 0.0;
                  else if (type == 1) out[s] = -std::expm1(a);
                  else out[s] = a;
            }
      }
}
