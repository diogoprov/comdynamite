// The loop of engine() of data-raw/q10b_engine.R, which documents it, in C++. Same operations
// and same random draws; data-raw/q10b_validation.R compares the two.
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List engine_loop(NumericMatrix n0, NumericMatrix p0, NumericMatrix g0, NumericVector sigma2,
                 NumericVector r_max, NumericMatrix alpha, NumericMatrix env, IntegerVector steps,
                 double dispersal, double var_p, double omega, bool selects, double nu,
                 bool dynamic, NumericVector vm, bool fixed_p, double ne_floor,
                 NumericVector size, IntegerVector record) {
  NumericMatrix n = clone(n0), p = clone(p0), g = clone(g0);
  const int m = n.nrow(), k = n.ncol(), len = steps.size();
  const bool kernel = R_finite(omega), drifts = R_finite(nu);
  const double w2 = omega * omega + 2 * var_p;
  std::vector<double> env_var(k), grown(m * k), rate(m * k), width(m * k), grad(m * k),
    crowd(m * k), ne(m * k), em(m);
  for (int j = 0; j < k; j++) env_var[j] = var_p - g(0, j);
  NumericMatrix growth(k, len), local(k, len);
  List kept;
  CharacterVector kept_names;
  for (int t = 0; t < len; t++) {
    const int now = steps[t] - 1;
    std::fill(crowd.begin(), crowd.end(), 0.0);
    std::fill(grad.begin(), grad.end(), 0.0);
    for (int j = 0; j < k; j++) {
      if (!NumericVector::is_na(size[j])) continue;  // inert
      for (int i = 0; i < k; i++) for (int x = 0; x < m; x++) {
        double add = n(x, j) * alpha(j, i);
        if (kernel) {
          const double d = p(x, i) - p(x, j);
          add *= std::exp(-d * d / (2 * w2));
          if (selects) grad[x + m * i] += add * d / w2;
        }
        crowd[x + m * i] += add;
      }
    }
    for (int i = 0; i < k; i++) {
      double before = 0, sum_rate = 0;
      for (int x = 0; x < m; x++) {
        const int c = x + m * i;
        const double e = env(x, now);
        width[c] = sigma2[i] + (fixed_p ? var_p : g(x, i) + env_var[i]);
        const double d = e - p(x, i);
        rate[c] = r_max[i] * std::sqrt(sigma2[i] / width[c]) * std::exp(-d * d / (2 * width[c])) /
          (1 + crowd[c]);
        before += n(x, i);
        sum_rate += rate[c];
        grown[c] = n(x, i) * rate[c];
        if (grown[c] > 0) {
          double shift = g(x, i) / width[c] * d;
          if (selects) shift += g(x, i) * grad[c] / (1 + crowd[c]);
          p(x, i) += shift;
        }
      }
      growth(i, t) = before;
      local(i, t) = sum_rate / m - 1;
    }
    if (drifts) for (int i = 0; i < k; i++) for (int x = 0; x < m; x++) {
      const int c = x + m * i;
      ne[c] = std::max(nu * grown[c], ne_floor);
      if (grown[c] > 0 && g(x, i) > 0) p(x, i) += R::rnorm(0, std::sqrt(g(x, i) / ne[c]));
    }
    for (int i = 0; i < k; i++) {
      double total = 0, tp = 0, tg = 0;
      for (int x = 0; x < m; x++) {
        const int c = x + m * i;
        if (dynamic && grown[c] > 0) {
          const double keep = drifts ? std::max(1 - 1 / (2 * ne[c]), 0.0) : 1;
          g(x, i) = std::max(g(x, i) * keep + vm[i] - g(x, i) * g(x, i) / width[c], 0.0);
        }
        em[x] = grown[c] * dispersal;
        total += em[x];
        tp += em[x] * p(x, i);
        tg += em[x] * g(x, i);
      }
      double after = 0;
      for (int x = 0; x < m; x++) {
        const int c = x + m * i;
        const double stay = grown[c] - em[x];
        const double sum = stay + (total - em[x]) / (m - 1);
        if (sum > 0) {
          p(x, i) = (stay * p(x, i) + (tp - em[x] * p(x, i)) / (m - 1)) / sum;
          if (dynamic) g(x, i) = (stay * g(x, i) + (tg - em[x] * g(x, i)) / (m - 1)) / sum;
        }
        n(x, i) = sum;
        after += sum;
      }
      growth(i, t) = std::log(after / growth(i, t));
      if (!NumericVector::is_na(size[i])) for (int x = 0; x < m; x++) n(x, i) *= size[i] / after;
    }
    for (int q = 0; q < record.size(); q++) if (record[q] == t + 1) {
      kept.push_back(List::create(_["n"] = clone(n), _["p"] = clone(p), _["g"] = clone(g)));
      kept_names.push_back(std::to_string(t + 1));
    }
    Rcpp::checkUserInterrupt();
  }
  if (kept.size()) kept.attr("names") = kept_names;
  return List::create(_["state"] = List::create(_["n"] = n, _["p"] = p, _["g"] = g),
                      _["growth"] = growth, _["local"] = local, _["kept"] = kept);
}
