#include <Rcpp.h>
#include <queue>
#include <vector>
#include <cmath>
using namespace Rcpp;

// Lazy-greedy ("CELF") forward stepwise selection for `ps_prioritize(method = "optimal")`.
//
// At each step, the site with the highest marginal value (conservation benefit gained by protecting it, divided by
// its cost) is selected. With `lambda >= 0` the benefit function is concave and nondecreasing, so as range
// protection grows, each site's marginal value can only decrease. A site's most recently computed value is therefore
// an upper bound on its current value. Sites are kept in a priority queue ordered by these bounds; at each step, the
// top site is recomputed, and once the top site's value is current, no other site can beat it. This gives the same
// selections as evaluating every site at every step, but typically requires only a small fraction of the evaluations.
// Ties are broken by lowest site index, matching `which.max()`.
//
// tm_p, tm_i, tm_x: slots of a dgCMatrix (edges x sites) giving each site's fraction of each edge's range.
// e: edge weights. b0: initial protection of each edge's range. delta: protection gained by selecting each site
// (sites with delta <= 0 are never selected). cost: site costs. tick: R function called with the step number,
// for progress reporting (if `progress` is true).

namespace {

// Conservation benefit function: (1 - (1 - x)^L)^(1/L), with L = 2^lambda (see `benefit()` in R). For integer
// lambda >= 0, x^L is `lambda` repeated squarings and x^(1/L) is `lambda` repeated square roots, which is much
// faster than pow().
struct Benefit {
      double L, iL;
      bool int_lambda;
      int nl;
      explicit Benefit(double lambda) :
            L(std::pow(2.0, lambda)), iL(1.0 / std::pow(2.0, lambda)),
            int_lambda(lambda >= 0 && lambda <= 30 && lambda == std::floor(lambda)), nl((int) lambda) {}
      inline double operator()(double x) const {
            if (x > 1.0) x = 1.0;
            if (int_lambda) {
                  double q = 1.0 - x;
                  for (int s = 0; s < nl; s++) q *= q;
                  double y = 1.0 - q;
                  for (int s = 0; s < nl; s++) y = std::sqrt(y);
                  return y;
            }
            return std::pow(1.0 - std::pow(1.0 - x, L), iL);
      }
};

// marginal value of site j: the gain in benefit, summed over the edges where it occurs, divided by its cost
inline double site_value(int j, const IntegerVector& tm_p, const IntegerVector& tm_i, const NumericVector& tm_x,
                         const NumericVector& e, const std::vector<double>& b, const std::vector<double>& bb,
                         const NumericVector& delta, const NumericVector& cost, const Benefit& benefit) {
      double s = 0.0;
      const double dj = delta[j];
      for (int r = tm_p[j]; r < tm_p[j + 1]; r++) {
            const int k = tm_i[r];
            s += e[k] * (benefit(b[k] + tm_x[r] * dj) - bb[k]);
      }
      return s / cost[j];
}

struct Entry {
      double value;
      int site;   // 0-based
      int stamp;  // step in which `value` was computed
};

// queue order: higher value first, ties to lower site index
struct Below {
      bool operator()(const Entry& a, const Entry& b) const {
            if (a.value != b.value) return a.value < b.value;
            return a.site > b.site;
      }
};

}

// [[Rcpp::export]]
IntegerVector prioritize_lazy_cpp(IntegerVector tm_p, IntegerVector tm_i, NumericVector tm_x,
                                  NumericVector e, NumericVector b0, NumericVector delta, NumericVector cost,
                                  double lambda, int n_iter, bool progress, Function tick) {
      const int n = tm_p.size() - 1;
      const Benefit benefit(lambda);

      // current protection and benefit of each edge
      std::vector<double> b(b0.begin(), b0.end());
      std::vector<double> bb(b.size());
      for (size_t k = 0; k < b.size(); k++) bb[k] = benefit(b[k]);

      auto value = [&](int j) { return site_value(j, tm_p, tm_i, tm_x, e, b, bb, delta, cost, benefit); };

      std::priority_queue<Entry, std::vector<Entry>, Below> queue;
      std::vector<int> stamp(n, 0);
      std::vector<char> selected(n, 0);
      for (int j = 0; j < n; j++) {
            if (j % 1024 == 0) checkUserInterrupt();
            if (delta[j] > 0) {
                  stamp[j] = 1;
                  queue.push({value(j), j, 1});
            }
      }

      const int tick_every = n_iter / 100 > 0 ? n_iter / 100 : 1;
      IntegerVector y(n, NA_INTEGER);
      for (int i = 1; i <= n_iter; i++) {
            if (i % 1024 == 0) checkUserInterrupt();
            int j = -1;
            while (!queue.empty()) {
                  Entry top = queue.top();
                  queue.pop();
                  if (selected[top.site] || top.stamp != stamp[top.site]) continue; // superseded entry
                  if (top.stamp == i) { j = top.site; break; }                     // current value: select
                  stamp[top.site] = i;                                              // stale value: recompute
                  queue.push({value(top.site), top.site, i});
            }
            if (j < 0) break; // no eligible sites remain

            y[j] = i;
            selected[j] = 1;
            const double dj = delta[j];
            for (int r = tm_p[j]; r < tm_p[j + 1]; r++) {
                  const int k = tm_i[r];
                  b[k] += tm_x[r] * dj;
                  bb[k] = benefit(b[k]);
            }
            if (progress && (i % tick_every == 0 || i == n_iter)) tick(i);
      }
      return y;
}


// Marginal values of all sites, given current edge protection `b`, for the full-evaluation algorithm used by
// `ps_prioritize()` with `method = "probable"` or negative `lambda`. Sites with `delta` <= 0 (or NA) get NA.
// [[Rcpp::export]]
NumericVector site_values_cpp(IntegerVector tm_p, IntegerVector tm_i, NumericVector tm_x,
                              NumericVector e, NumericVector b, NumericVector delta, NumericVector cost,
                              double lambda) {
      const int n = tm_p.size() - 1;
      const Benefit benefit(lambda);
      std::vector<double> bv(b.begin(), b.end());
      std::vector<double> bb(bv.size());
      for (size_t k = 0; k < bv.size(); k++) bb[k] = benefit(bv[k]);
      NumericVector mv(n, NA_REAL);
      for (int j = 0; j < n; j++) {
            if (j % 1024 == 0) checkUserInterrupt();
            if (delta[j] > 0) mv[j] = site_value(j, tm_p, tm_i, tm_x, e, bv, bb, delta, cost, benefit);
      }
      return mv;
}
