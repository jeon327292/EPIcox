// MCMC chain of EPI (Bayesian discrete-hazard Cox model with the KL-divergence prior built from external risk predictions), written in Rcpp.
// Used by Setting1 and Setting2-2 (outcome model X1, X2, Z ; Z | X linear : has_z2 = FALSE) and
//         Setting2-1 (outcome model X1-X6, Z1, Z2 ; Z2 | X logistic, Z1 | X, Z2 linear : has_z2 = TRUE, x5col = -1).
// Options : lasso (adaptive Bayesian LASSO on the coefficients gamma1 of the Z1 working model), update_nu (estimate the baseline hazard shift nu),
//           update_ad (update the latent external probabilities p_AD with the Dirichlet prior ; FALSE = p_AD fixed at the given values, i.e. the true external information).
// The chain follows exactly the updates of the R scripts of the earlier settings (random-walk Metropolis for theta, lambda, gamma, sig2, nu ; Dirichlet
// random walk for p_AD ; Gibbs for the LASSO scale parameters), in the same order per iteration:
//   theta -> lambda -> gamma1 -> (zeta2, alpha) -> gamma2 -> sig2 -> p_AD -> nu
// Random numbers come from R's generator, so set.seed() in R controls the chain.
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

#ifdef __APPLE__
extern "C" void vvexp(double*, const double*, const int*);     // Accelerate (vectorized exp), linked with -framework Accelerate
static inline void vexp(double* y, const double* x, int n) { vvexp(y, x, &n); }
#else
static inline void vexp(double* y, const double* x, int n) { for (int i = 0; i < n; i++) y[i] = std::exp(x[i]); }
#endif

typedef std::vector<double> vec;
static const double NEG = -9999.0;
static inline double lg(double x) { return x > 0 ? std::log(x) : NEG; }       // log(0) = -Inf is replaced by -9999 (as in the R code)

static vec rowmajor(const NumericMatrix& M) {
  int n = M.nrow(), p = M.ncol(); vec out((size_t)n * p);
  for (int i = 0; i < n; i++) for (int j = 0; j < p; j++) out[(size_t)i * p + j] = M(i, j);
  return out;
}

// inverse-Gaussian random draw (mean mu, shape lambda) : Michael, Schucany and Haas (1976) ; the smaller root is written in the numerically stable form
// x1 = mu / (1 + a + sqrt(a^2 + 2a)), a = mu*y/(2*lambda), y ~ chi-square(1), which stays accurate when mu is huge (gamma close to 0 in the LASSO update)
static double rinvgauss1(double mu, double lambda) {
  double z = norm_rand(); double y = z * z;
  double a = mu * y / (2 * lambda);
  double x = mu / (1 + a + std::sqrt(a * a + 2 * a));
  double u = unif_rand();
  return (u <= mu / (mu + x)) ? x : mu * mu / x;
}

// [[Rcpp::export]]
NumericVector rinvgauss_cpp(int n, double mu, double lambda) { NumericVector out(n); for (int i = 0; i < n; i++) out[i] = rinvgauss1(mu, lambda); return out; }

static double ldirichlet(const double* x, const double* a) {
  double sa = a[0] + a[1] + a[2];
  double v = std::lgamma(sa);
  for (int k = 0; k < 3; k++) v += -std::lgamma(a[k]) + (a[k] - 1) * std::log(x[k]);
  return v;
}

struct KL {
  // ---- data ----
  int n, pth, px, p1, p2, G, B; bool has_z2; int x5col;
  vec Xo, W1a, W1b, Wo, W2, Z1, gn, gw, dirp;
  std::vector<int> del, Z2b;
  int ti0[2];                      // 0-based index of log_baseline_surv for S0(t_k*)
  double beta_a, beta_b, sd_flat;
  // ---- work buffers ----
  vec E, Wt, tmp;                  // E : exp(linear predictor), n x B x G ; Wt : branch weights, n x B

  KL(const List& d) {
    NumericMatrix Xm = d["X_out"];
    n = Xm.nrow(); pth = Xm.ncol(); px = as<int>(d["px"]); has_z2 = as<bool>(d["has_z2"]); x5col = as<int>(d["x5col"]);
    Xo = rowmajor(Xm);
    NumericMatrix A = d["W1a"]; p1 = A.ncol(); W1a = rowmajor(A);
    if (has_z2) { NumericMatrix Bm = d["W1b"]; W1b = rowmajor(Bm); NumericMatrix W2m = d["W2"]; p2 = W2m.ncol(); W2 = rowmajor(W2m); Z2b = as<std::vector<int> >(d["Z2bin"]); }
    else p2 = 0;
    NumericMatrix Om = d["W1obs"]; Wo = rowmajor(Om);
    Z1 = as<vec>(d["Z1"]); del = as<std::vector<int> >(d["delta"]);
    gn = as<vec>(d["gh_nodes"]); gw = as<vec>(d["gh_weights"]); G = (int)gn.size();
    IntegerVector ti = d["time_idx"]; ti0[0] = ti[0] - 1; ti0[1] = ti[1] - 1;
    NumericMatrix Dm = d["dir_param"]; dirp = rowmajor(Dm);
    beta_a = as<double>(d["beta_a"]); beta_b = as<double>(d["beta_b"]); sd_flat = as<double>(d["sd_flat"]);
    B = has_z2 ? 2 : 1;
    E.assign((size_t)n * B * G, 0.0); tmp.assign((size_t)n * B * G, 0.0); Wt.assign((size_t)n * B, 0.0);
  }

  // ---- E = exp(theta-linear-predictor) for every subject, branch (Z2 = -0.5, +0.5) and Gauss-Hermite node ----
  void build_E(const vec& th, const vec& g1, const vec& g2, double sig2, double nu) {
    double sd = std::sqrt(sig2);
    for (int i = 0; i < n; i++) {
      double lp = nu;
      const double* xi = &Xo[(size_t)i * pth];
      for (int j = 0; j < px; j++) lp += xi[j] * th[j];
      double pz = 0;
      if (has_z2) {
        double lin = 0; const double* w2 = &W2[(size_t)i * p2];
        for (int j = 0; j < p2; j++) lin += w2[j] * g2[j];
        pz = 1.0 / (1.0 + std::exp(-lin));
      }
      for (int b = 0; b < B; b++) {
        double z2 = (b == 0) ? -0.5 : 0.5;
        double off = has_z2 ? (th[px + 1] * z2 + (x5col >= 0 ? th[px + 2] * z2 * xi[x5col] : 0.0)) : 0.0;   // x5col < 0 : no Z2 x X interaction (Setting2-1)
        const double* wi = (b == 0) ? &W1a[(size_t)i * p1] : &W1b[(size_t)i * p1];
        double mu = 0; for (int j = 0; j < p1; j++) mu += wi[j] * g1[j];
        Wt[(size_t)i * B + b] = has_z2 ? ((b == 0) ? 1.0 - pz : pz) : 1.0;
        size_t base = ((size_t)i * B + b) * G;
        for (int g = 0; g < G; g++) tmp[base + g] = lp + off + th[px] * (mu + sd * gn[g]);
      }
    }
    vexp(E.data(), tmp.data(), (int)E.size());
  }
  // S_i = E_{Z|X}[ S(t|X,Z) ] = sum_b Wt_ib sum_g gw_g exp( E_ibg * L ), L = log S0(t)
  void S_from_E(double L, double* S) {
    for (size_t k = 0; k < E.size(); k++) tmp[k] = E[k] * L;
    vexp(tmp.data(), tmp.data(), (int)tmp.size());
    for (int i = 0; i < n; i++) {
      double s = 0;
      for (int b = 0; b < B; b++) {
        size_t base = ((size_t)i * B + b) * G; double t = 0;
        for (int g = 0; g < G; g++) t += gw[g] * tmp[base + g];
        s += Wt[(size_t)i * B + b] * t;
      }
      S[i] = s;
    }
  }
  static void P_from_S(int n, const double* S1, const double* S2, double* P) {
    for (int i = 0; i < n; i++) { P[3 * i] = 1 - S1[i]; P[3 * i + 1] = S1[i] - S2[i]; P[3 * i + 2] = S2[i]; }
  }
  // L[k] = log S0(t_k*) = sum_{j < ti0[k]} log(1 - lambda_j)
  void Lstar(const vec& lam, double* L) {
    L[0] = 0; L[1] = 0;
    for (int j = 0; j < ti0[1]; j++) { double v = std::log(1 - lam[j]); if (j < ti0[0]) L[0] += v; L[1] += v; }
  }
  // hazard / survival log-likelihood of the internal data
  double loglik_ipd(const vec& th, const vec& lam) {
    double ll = 0, cum = 0;
    for (int i = 0; i < n; i++) {
      double lp = 0; const double* xi = &Xo[(size_t)i * pth];
      for (int j = 0; j < pth; j++) lp += xi[j] * th[j];
      double e = std::exp(lp);
      if (del[i] == 1) ll += std::log(1.0 - std::pow(1.0 - lam[i], e));
      ll += cum * e;
      cum += std::log(1 - lam[i]);
    }
    return ll;
  }
  double ll_z1(const vec& g1, double sig2) {
    double rss = 0;
    for (int i = 0; i < n; i++) { double m = 0; const double* wi = &Wo[(size_t)i * p1]; for (int j = 0; j < p1; j++) m += wi[j] * g1[j]; double r = Z1[i] - m; rss += r * r; }
    return -0.5 * n * std::log(2 * M_PI * sig2) - 0.5 * rss / sig2;
  }
  double ll_z2(const vec& g2) {
    double s = 0;
    for (int i = 0; i < n; i++) { double lin = 0; const double* w2 = &W2[(size_t)i * p2]; for (int j = 0; j < p2; j++) lin += w2[j] * g2[j]; s += Z2b[i] * lin - std::log1p(std::exp(lin)); }
    return s;
  }
  static double dkl(int n, const double* pad, const double* ph) {
    double s = 0;
    for (int k = 0; k < 3 * n; k++) s += (lg(pad[k]) - lg(ph[k])) * pad[k];
    return s;
  }
  static double gmm(int n, const double* pad, const double* ph) {
    double qb[3] = {0, 0, 0};
    for (int i = 0; i < n; i++) for (int k = 0; k < 3; k++) qb[k] += ph[3 * i + k] - pad[3 * i + k];
    for (int k = 0; k < 3; k++) qb[k] /= n;
    double S[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for (int i = 0; i < n; i++) { double c[3]; for (int k = 0; k < 3; k++) c[k] = ph[3 * i + k] - pad[3 * i + k] - qb[k];
      for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) S[a][b] += c[a] * c[b]; }
    double nn = (double)n * n;
    for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) S[a][b] /= nn;
    for (int a = 0; a < 3; a++) S[a][a] += 1e-4;
    double det = S[0][0]*(S[1][1]*S[2][2]-S[1][2]*S[2][1]) - S[0][1]*(S[1][0]*S[2][2]-S[1][2]*S[2][0]) + S[0][2]*(S[1][0]*S[2][1]-S[1][1]*S[2][0]);
    double I[3][3];
    I[0][0] = (S[1][1]*S[2][2]-S[1][2]*S[2][1])/det; I[0][1] = (S[0][2]*S[2][1]-S[0][1]*S[2][2])/det; I[0][2] = (S[0][1]*S[1][2]-S[0][2]*S[1][1])/det;
    I[1][0] = (S[1][2]*S[2][0]-S[1][0]*S[2][2])/det; I[1][1] = (S[0][0]*S[2][2]-S[0][2]*S[2][0])/det; I[1][2] = (S[0][2]*S[1][0]-S[0][0]*S[1][2])/det;
    I[2][0] = (S[1][0]*S[2][1]-S[1][1]*S[2][0])/det; I[2][1] = (S[0][1]*S[2][0]-S[0][0]*S[2][1])/det; I[2][2] = (S[0][0]*S[1][1]-S[0][1]*S[1][0])/det;
    double q = 0;
    for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) q += qb[a] * I[a][b] * qb[b];
    return -0.5 * q;
  }
  // prior helpers
  double lpr_flat(const vec& v) { double s = 0; for (size_t j = 0; j < v.size(); j++) s += R::dnorm(v[j], 0, sd_flat, 1); return s; }
  double lpr_lasso(const vec& v, const vec& zeta2) { double s = 0; for (size_t j = 0; j < v.size(); j++) s += R::dnorm(v[j], 0, std::sqrt(zeta2[j]), 1); return s; }
  static double lpr_sig2(double x) { return -2 * std::log(x) - 1.0 / x; }     // Inverse-Gamma(shape = 1, rate = 1)
};

// [[Rcpp::export]]
List epi_eval(List dat, List par) {
  KL m(dat);
  vec th = as<vec>(par["theta"]), lam = as<vec>(par["lambda"]), g1 = as<vec>(par["gamma1"]), g2 = m.has_z2 ? as<vec>(par["gamma2"]) : vec();
  double sig2 = as<double>(par["sig2"]), nu = as<double>(par["nu"]);
  NumericMatrix pad = par["prob_ad"]; vec PA = rowmajor(pad);
  double L[2]; m.Lstar(lam, L);
  m.build_E(th, g1, g2, sig2, nu);
  vec S1(m.n), S2(m.n), P(3 * m.n);
  m.S_from_E(L[0], S1.data()); m.S_from_E(L[1], S2.data()); KL::P_from_S(m.n, S1.data(), S2.data(), P.data());
  NumericMatrix Pm(m.n, 3); for (int i = 0; i < m.n; i++) for (int k = 0; k < 3; k++) Pm(i, k) = P[3 * i + k];
  return List::create(_["loglkh"] = m.loglik_ipd(th, lam), _["prob_hat"] = Pm, _["D_kl"] = KL::dkl(m.n, PA.data(), P.data()),
                      _["loglkh_nu"] = KL::gmm(m.n, PA.data(), P.data()), _["ll_z1"] = m.ll_z1(g1, sig2), _["ll_z2"] = m.has_z2 ? m.ll_z2(g2) : 0.0);
}

// [[Rcpp::export]]
List epi_chain(List dat, List init, List tune, List opt) {
  KL m(dat);
  const int n = m.n, pth = m.pth, p1 = m.p1, p2 = m.p2;
  vec th = as<vec>(init["theta"]), lam = as<vec>(init["lambda"]), g1 = as<vec>(init["gamma1"]), g2 = m.has_z2 ? as<vec>(init["gamma2"]) : vec();
  double sig2 = as<double>(init["sig2"]), nu = as<double>(init["nu"]);
  vec zeta2 = as<vec>(init["zeta2"]), alpha = as<vec>(init["alpha"]);
  NumericMatrix pad0 = init["prob_ad"]; vec PA = rowmajor(pad0);
  vec st_th = as<vec>(tune["step_theta"]), st_g1 = as<vec>(tune["step_gamma1"]), st_g2 = m.has_z2 ? as<vec>(tune["step_gamma2"]) : vec(), st_lam = as<vec>(tune["step_lambda"]);
  double st_sig2 = as<double>(tune["step_sig2"]), st_nu = as<double>(tune["step_nu"]), kappa = as<double>(tune["kappa"]);
  double a_shape = as<double>(tune["alpha_shape"]), a_rate = as<double>(tune["alpha_rate"]);
  const int n_iter = as<int>(opt["n_iter"]), print_every = as<int>(opt["print_every"]);
  const bool lasso = as<bool>(opt["lasso"]), update_nu = as<bool>(opt["update_nu"]), update_ad = as<bool>(opt["update_ad"]);

  // draws
  NumericMatrix th_d(n_iter, pth), lam_d(n_iter, n), g1_d(n_iter, p1), g2_d(n_iter, std::max(p2, 1)), z2_d(n_iter, p1), al_d(n_iter, p1), ps(n_iter, 2);
  NumericVector sig2_d(n_iter), nu_d(n_iter);
  NumericVector pad_d(Dimension(n_iter, n, 3));
  NumericMatrix a_th(n_iter, pth), a_lam(n_iter, n), a_g1(n_iter, p1), a_g2(n_iter, std::max(p2, 1)), a_ad(n_iter, n);
  NumericVector a_sig2(n_iter), a_nu(n_iter);

  // current state
  vec S1(n), S2(n), P(3 * n), S1q(n), S2q(n), Pq(3 * n);
  double L[2], Lq[2];
  m.Lstar(lam, L); m.build_E(th, g1, g2, sig2, nu);
  m.S_from_E(L[0], S1.data()); m.S_from_E(L[1], S2.data()); KL::P_from_S(n, S1.data(), S2.data(), P.data());
  double ll = m.loglik_ipd(th, lam), llz1 = m.ll_z1(g1, sig2), llz2 = m.has_z2 ? m.ll_z2(g2) : 0.0;
  double Dk = KL::dkl(n, PA.data(), P.data()), lnu = KL::gmm(n, PA.data(), P.data());
  double lp_sig2 = KL::lpr_sig2(sig2), lp_nu = R::dnorm(nu, 0, 100, 1);
  auto lprior_g1 = [&](const vec& v) { return lasso ? m.lpr_lasso(v, zeta2) : m.lpr_flat(v); };
  // evaluate proposal quantities for new parameters (all but lambda)
  auto eval_q = [&](const vec& tq, const vec& g1q, const vec& g2q, double s2q, double nuq, const vec& lamq) {
    m.Lstar(lamq, Lq); m.build_E(tq, g1q, g2q, s2q, nuq);
    m.S_from_E(Lq[0], S1q.data()); m.S_from_E(Lq[1], S2q.data()); KL::P_from_S(n, S1q.data(), S2q.data(), Pq.data());
  };
  auto accept_q = [&]() { S1 = S1q; S2 = S2q; P = Pq; L[0] = Lq[0]; L[1] = Lq[1]; };

  for (int it = 0; it < n_iter; it++) {
    if (it % 50 == 0) Rcpp::checkUserInterrupt();

    // ---- theta one by one ----
    for (int j = 0; j < pth; j++) {
      vec tq = th; tq[j] = R::rnorm(th[j], st_th[j]);
      double llq = m.loglik_ipd(tq, lam);
      eval_q(tq, g1, g2, sig2, nu, lam);
      double Dq = KL::dkl(n, PA.data(), Pq.data()), lq = KL::gmm(n, PA.data(), Pq.data());
      double logden = ll - Dk + m.lpr_flat(th) + lnu, lognum = llq - Dq + m.lpr_flat(tq) + lq;
      if (std::log(unif_rand()) < lognum - logden) { th = tq; ll = llq; accept_q(); Dk = Dq; lnu = lq; a_th(it, j) = 1; }
      th_d(it, j) = th[j];
    }

    // ---- lambda one by one (failures only, in reverse order) ----
    {
      vec ex(n), after(n);
      for (int i = 0; i < n; i++) { double lp = 0; for (int j = 0; j < pth; j++) lp += m.Xo[(size_t)i * pth + j] * th[j]; ex[i] = std::exp(lp); }
      double run = 0; for (int i = n - 1; i >= 0; i--) { after[i] = run; run += ex[i]; }
      m.build_E(th, g1, g2, sig2, nu);                     // the exp(linear predictor) are fixed during the lambda updates
      for (int l = n - 1; l >= 0; l--) {
        if (m.del[l] != 1) continue;
        double lq = R::rnorm(lam[l], st_lam[l]);
        if (!(lq > 0 && lq < 1)) continue;
        double e = ex[l];
        double lk0 = std::log(1.0 - std::pow(1.0 - lam[l], e)) + std::log(1 - lam[l]) * after[l];
        double lk1 = std::log(1.0 - std::pow(1.0 - lq, e)) + std::log(1 - lq) * after[l];
        double lpr0 = R::dbeta(lam[l], m.beta_a, m.beta_b, 1), lpr1 = R::dbeta(lq, m.beta_a, m.beta_b, 1);
        double d = std::log(1 - lq) - std::log(1 - lam[l]);
        bool ch0 = l < m.ti0[0], ch1 = l < m.ti0[1];
        Lq[0] = L[0] + (ch0 ? d : 0.0); Lq[1] = L[1] + (ch1 ? d : 0.0);
        double Dq = Dk, lnq = lnu;
        if (ch1) {
          S1q = S1; S2q = S2;
          if (ch0) m.S_from_E(Lq[0], S1q.data());
          m.S_from_E(Lq[1], S2q.data());
          KL::P_from_S(n, S1q.data(), S2q.data(), Pq.data());
          Dq = KL::dkl(n, PA.data(), Pq.data()); lnq = KL::gmm(n, PA.data(), Pq.data());
        }
        double logden = lk0 - Dk + lpr0 + lnu, lognum = lk1 - Dq + lpr1 + lnq;
        if (std::log(unif_rand()) < lognum - logden) {
          lam[l] = lq; L[0] = Lq[0]; L[1] = Lq[1];
          if (ch1) { S1 = S1q; S2 = S2q; P = Pq; }
          Dk = Dq; lnu = lnq; a_lam(it, l) = 1;
        }
      }
      for (int i = 0; i < n; i++) lam_d(it, i) = lam[i];
      // refresh the current quantities from scratch
      m.Lstar(lam, L); m.build_E(th, g1, g2, sig2, nu);
      m.S_from_E(L[0], S1.data()); m.S_from_E(L[1], S2.data()); KL::P_from_S(n, S1.data(), S2.data(), P.data());
      ll = m.loglik_ipd(th, lam); Dk = KL::dkl(n, PA.data(), P.data()); lnu = KL::gmm(n, PA.data(), P.data());
    }

    // ---- gamma1 one by one (Z1 working model) ----
    for (int j = 0; j < p1; j++) {
      vec gq = g1; gq[j] = R::rnorm(g1[j], st_g1[j]);
      double lzq = m.ll_z1(gq, sig2);
      eval_q(th, gq, g2, sig2, nu, lam);
      double Dq = KL::dkl(n, PA.data(), Pq.data()), lq = KL::gmm(n, PA.data(), Pq.data());
      double logden = llz1 - Dk + lprior_g1(g1) + lnu, lognum = lzq - Dq + lprior_g1(gq) + lq;
      if (std::log(unif_rand()) < lognum - logden) { g1 = gq; llz1 = lzq; accept_q(); Dk = Dq; lnu = lq; a_g1(it, j) = 1; }
      g1_d(it, j) = g1[j];
    }

    // ---- adaptive LASSO scale parameters (Gibbs) ----
    if (lasso) {
      for (int j = 0; j < p1; j++) {
        double g2j = std::max(g1[j] * g1[j], 1e-200);
        zeta2[j] = 1.0 / rinvgauss1(std::sqrt(alpha[j] / g2j), alpha[j]);
      }
      for (int j = 0; j < p1; j++) alpha[j] = R::rgamma(a_shape + 1, 1.0 / (a_rate + 0.5 * zeta2[j]));
    }
    for (int j = 0; j < p1; j++) { z2_d(it, j) = zeta2[j]; al_d(it, j) = alpha[j]; }

    // ---- gamma2 one by one (Z2 | X logistic) ----
    if (m.has_z2) for (int j = 0; j < p2; j++) {
      vec gq = g2; gq[j] = R::rnorm(g2[j], st_g2[j]);
      double lzq = m.ll_z2(gq);
      eval_q(th, g1, gq, sig2, nu, lam);
      double Dq = KL::dkl(n, PA.data(), Pq.data()), lq = KL::gmm(n, PA.data(), Pq.data());
      double logden = llz2 - Dk + m.lpr_flat(g2) + lnu, lognum = lzq - Dq + m.lpr_flat(gq) + lq;
      if (std::log(unif_rand()) < lognum - logden) { g2 = gq; llz2 = lzq; accept_q(); Dk = Dq; lnu = lq; a_g2(it, j) = 1; }
      g2_d(it, j) = g2[j];
    }

    // ---- sig2 ----
    {
      double sq = R::rnorm(sig2, st_sig2);
      if (sq > 0) {
        double lzq = m.ll_z1(g1, sq);
        eval_q(th, g1, g2, sq, nu, lam);
        double Dq = KL::dkl(n, PA.data(), Pq.data()), lq = KL::gmm(n, PA.data(), Pq.data());
        double logden = llz1 - Dk + lp_sig2 + lnu, lognum = lzq - Dq + KL::lpr_sig2(sq) + lq;
        if (std::log(unif_rand()) < lognum - logden) { sig2 = sq; llz1 = lzq; accept_q(); Dk = Dq; lnu = lq; lp_sig2 = KL::lpr_sig2(sq); a_sig2[it] = 1; }
      }
      sig2_d[it] = sig2;
    }

    // ---- latent external probabilities p_AD (Dirichlet random walk, Dirichlet prior from the external estimate) ----
    if (update_ad) {
      for (int pp = 0; pp < n; pp++) {
        double cur[3], q[3], ac[3], aq[3];
        for (int k = 0; k < 3; k++) cur[k] = PA[3 * pp + k];
        double s = 0; for (int k = 0; k < 3; k++) { ac[k] = kappa * cur[k]; q[k] = R::rgamma(ac[k], 1.0); s += q[k]; }
        for (int k = 0; k < 3; k++) q[k] /= s;
        if (q[0] > 0 && q[1] > 0 && q[2] > 0) {
          double klc = 0, klq = 0;
          for (int k = 0; k < 3; k++) { klc += std::log(cur[k] / P[3 * pp + k]) * cur[k]; klq += std::log(q[k] / P[3 * pp + k]) * q[k]; aq[k] = kappa * q[k]; }
          double lnc = KL::gmm(n, PA.data(), P.data());
          vec PAq = PA; for (int k = 0; k < 3; k++) PAq[3 * pp + k] = q[k];
          double lnq = KL::gmm(n, PAq.data(), P.data());
          const double* dp = &m.dirp[3 * pp];
          double lpri = ldirichlet(cur, dp), lprop = ldirichlet(cur, aq), lpriq = ldirichlet(q, dp), lpropq = ldirichlet(q, ac);
          double logden = lnc - klc + lpri + lpropq, lognum = lnq - klq + lpriq + lprop;
          if (std::log(unif_rand()) < lognum - logden) { for (int k = 0; k < 3; k++) PA[3 * pp + k] = q[k]; a_ad(it, pp) = 1; }
        }
      }
      for (int i = 0; i < n; i++) for (int k = 0; k < 3; k++) pad_d[it + (size_t)n_iter * i + (size_t)n_iter * n * k] = PA[3 * i + k];
      Dk = KL::dkl(n, PA.data(), P.data()); lnu = KL::gmm(n, PA.data(), P.data());
    }

    // ---- baseline hazard shift nu ----
    if (update_nu) {
      double nq = R::rnorm(nu, st_nu);
      eval_q(th, g1, g2, sig2, nq, lam);
      double Dq = KL::dkl(n, PA.data(), Pq.data()), lq = KL::gmm(n, PA.data(), Pq.data());
      double lpq = R::dnorm(nq, 0, 100, 1);
      double logden = -Dk + lnu + lp_nu, lognum = -Dq + lq + lpq;
      if (std::log(unif_rand()) < lognum - logden) { nu = nq; lp_nu = lpq; accept_q(); Dk = Dq; lnu = lq; a_nu[it] = 1; }
    }
    nu_d[it] = nu;
    ps(it, 0) = ll; ps(it, 1) = -Dk;

    if (print_every > 0 && (it + 1) % print_every == 0) {
      Rcout << "Iteration " << it + 1 << " / " << n_iter << "  acc.theta ";
      for (int j = 0; j < pth; j++) { double s = 0; for (int t = 0; t <= it; t++) s += a_th(t, j); Rcout << std::round(1000.0 * s / (it + 1)) / 1000 << " "; }
      double sa = 0; for (int t = 0; t <= it; t++) sa += a_sig2[t]; Rcout << " acc.sig2 " << std::round(100.0 * sa / (it + 1)) / 100;
      if (update_nu) { double sn = 0; for (int t = 0; t <= it; t++) sn += a_nu[t]; Rcout << " acc.nu " << std::round(100.0 * sn / (it + 1)) / 100; }
      Rcout << std::endl;
    }
  }
  return List::create(_["theta_draw"] = th_d, _["lambda_draw"] = lam_d, _["gamma1_draw"] = g1_d, _["gamma2_draw"] = g2_d, _["sig2_draw"] = sig2_d, _["nu_draw"] = nu_d,
                      _["zeta2_draw"] = z2_d, _["alpha_draw"] = al_d, _["prob_ad_draw"] = pad_d, _["post_summary"] = ps,
                      _["acc_theta"] = a_th, _["acc_lambda"] = a_lam, _["acc_gamma1"] = a_g1, _["acc_gamma2"] = a_g2, _["acc_sig2"] = a_sig2, _["acc_nu"] = a_nu, _["acc_ad"] = a_ad);
}
