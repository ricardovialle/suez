// Exact ML fits for map_interaction_qtl: all cis-SNPs of one gene per call (suez_fit_gene), the general per-SNP
// models of the local-ancestry mode (suez_fit_models), and the kernel and genotype rotations they use.
//
// Model on rotated data: Uy = UX b + e, e ~ N(0, diag(s (h lam + (1 - h)))). Every quantity the fits need is a
// weighted sum over contrasts t, sum_t f(h, lam_t) u_t v_t, with f = w = 1 / d, c w^2 or c^2 w^3 (c = lam - 1,
// d = h lam + (1 - h)). Contrasts are grouped by eigenvalue ("rows" below) so these become sum_r f_r(h) M_r(u, v)
// with moments M_r computed once per gene / SNP:
//  * non-null eigenvalues tied within a relative 1e-12 share one weight (taken at the group mean);
//  * the null group (eigen-decomposition noise around 0) is kept exact: f(c + delta) is expanded in delta to
//    order KN, one row per power (moments sum delta^k u v); where the truncation is not negligible at some h,
//    its contrasts are summed one by one at that h.
// The grid evaluates all h at once (moments x grid weights, a GEMM) and solves the per-SNP normal equations by
// the Schur complement on the shared X0 block. Where the normal equations cancel, values are recomputed from
// direct residuals. SNPs are processed in blocks (rotation, moments, grid, fits, bootstrap), so memory does not
// grow with the moments of a whole gene. Bootstrap normals are drawn in SNP and contrast order.
#define USE_FC_LEN_T
#include <RcppEigen.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include <cstdint>
#include <cstring>
#include <atomic>
#include <exception>
#include <system_error>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#if defined(__GLIBC__)
#include <malloc.h>   // malloc_trim
#elif defined(__APPLE__)
#include <malloc/malloc.h>   // malloc_zone_pressure_relief
#endif
using Eigen::ArrayXd; using Eigen::MatrixXd; using Eigen::VectorXd; using Eigen::VectorXi;
static const double NEG_INF = -std::numeric_limits<double>::infinity();
static const double POS_INF = std::numeric_limits<double>::infinity();
static const double L10 = 2.302585092994046;   // log(10)

// h grid: h = 0, x = log10(h / (1 - h)) uniform on [-5, 5] (80 points), h = 1.
static std::vector<double> make_grid() {
  const int nx = 80; const double xl = 5;
  std::vector<double> h(1, 0.0);
  for (int i = 0; i < nx; ++i) h.push_back(1 / (1 + std::pow(10.0, -(-xl + 2 * xl * i / (nx - 1.0)))));
  h.push_back(1); return h;
}
static const std::vector<double> HS = make_grid();
static const int NG = HS.size();
static const int MAX_PEAKS = 3;   // local maxima of the grid refined per fit

// Thresholds (why each value):
// Non-null eigenvalues within this relative spread share one weight: |w(lam) - w(lam_g)| / w <= h |dlam| / d
// <= |dlam| / lam <= 1e-12 at every h, so the log-likelihood moves by <= n 1e-12 (below the 1e-9 target).
static const double GROUP_RTOL = 1e-12;
// Eigenvalues <= this * max are numerical zeros of the kernel (R's eigen() leaves values up to ~1e-14 max):
// they are the null group, kept exact by the expansion below rather than tied.
static const double NULL_RTOL = 1e-12;
// Order of the expansion of f(c + delta) in delta for the null group, and the bound on its truncation:
// with rho = h max(delta) / d the relative error of every null weight is <= rho^(KN+1) <= 1e-13 (order 3 keeps
// the expansion valid up to x ~ 11 on the default kernel and x ~ 5.4 on a kernel scaled by 1e6).
static const int KN = 3;
static const double TAYLOR_TOL = 1e-13;
// Low-rank weights on the non-null rows (Spectrum::build_lr): used when K skeleton eigenvalues reproduce every weight
// at every h to LR_TOL (relative to the l1 size of that weight row, i.e. of sum |f| |M|), with K <= rows / LR_GAIN.
static const double LR_TOL = 1e-13;
static const int LR_MIN = 64, LR_GAIN = 4, LR_KMAX = 80;
// Grid: rss = y'Wy - rhs'b loses all digits when rss / y'Wy approaches eps; below 1e-10 the grid value is
// recomputed from direct residuals (near-perfect fits).
static const double CANCEL_GRID = 1e-10;
// Profile (Newton values, final values): g = coef . moments has relative error ~ eps sum|terms| / g; below 1e-3
// (error >~ 2e-13) it switches to direct residuals.
static const double CANCEL_PROF = 1e-3;
// Schur pivot (relative to the column's own weighted norm) below which the per-SNP system is solved by a
// pivoted LDLT on the full matrix (collinear SNP / interaction / covariates: PinvLDLT's pseudo-solve).
static const double SCHUR_PIVOT = 1e-10;
// SNPs per block: the per-SNP moments (rows x pairs x block doubles) are kept near MOMENT_BYTES, so memory does
// not grow with covariates x eigenvalue groups (30 covariates, GRM: ~100 pairs x ~200 rows -> ~25 SNPs), with
// blocks of 16..256 SNPs so the GEMMs stay wide.
static const double MOMENT_BYTES = 4 << 20;

// f(task, worker) for tasks [0, n) on up to nt threads (options(suez.threads)), tasks handed out one at a time. A
// task's result must not depend on the worker that runs it (per-worker scratch only), so outputs are identical at
// any thread count. f must not call the R API (no Rcpp::stop, no RNG); exceptions are rethrown on this thread.
template <class F> static void par_for(int n, int nt, F f) {
  nt = std::max(1, std::min(nt, n));
  if (nt == 1) { for (int t = 0; t < n; ++t) f(t, 0); return; }
  std::atomic<int> next(0); std::exception_ptr err; std::mutex mu;
  auto work = [&](int w) {
    for (int t; (t = next++) < n;)
      try { f(t, w); } catch (...) { std::lock_guard<std::mutex> g(mu); if (!err) err = std::current_exception(); next = n; }
  };
  std::vector<std::thread> th; th.reserve(nt - 1);
  try { for (int w = 1; w < nt; ++w) th.emplace_back(work, w); } catch (const std::system_error&) {}   // no more threads: use those that started
  work(0); for (auto& x : th) x.join();
  if (err) std::rethrow_exception(err);
}

static inline int pidx(int a, int b, int N) { if (a > b) std::swap(a, b); return a * N - a * (a - 1) / 2 + (b - a); }

// ---------------------------------------------------------------- eigenvalue groups
struct Weights {   // per-row coefficients of w, c w^2, c^2 w^3 at one h, and the trace terms
  ArrayXd a, b, e; double T1 = 0, T2 = 0, LD = 0; bool null_ok = true;
  ArrayXd d_, w_, cw_;   // scratch (no allocation per call)
  bool lr = false; ArrayXd ca, cb, ce;   // weights of the moment rows (Spectrum::RM) when the rows are compressed
  const ArrayXd& mw(int j) const { return lr ? (j == 0 ? ca : j == 1 ? cb : ce) : (j == 0 ? a : j == 1 ? b : e); }
};

struct Spectrum {
  struct Row { int t0, t1, k; double lam; };      // contrasts [t0, t1) (permuted order); k = power of delta
  int n, n0 = 0, K = 0; double lmin, lmax, c = 0, dmax = 0;
  std::vector<int> perm; std::vector<Row> rows;
  std::vector<std::vector<double>> dpow;         // dpow[k][t] = delta_t^k, t < n0 (null contrasts come first)
  std::vector<double> lamnull; double P[KN + 1] = {0};   // exact null eigenvalues; power sums of delta
  ArrayXd glam, gcnt;                                     // non-null rows: eigenvalue and size
  std::vector<int> run_end;   // for a singleton row (k = 0, one contrast): end of its run of singleton rows

  explicit Spectrum(const ArrayXd& lam) : n(lam.size()), perm(lam.size()) {
    for (int i = 0; i < n; ++i) perm[i] = i;
    std::stable_sort(perm.begin(), perm.end(), [&](int a, int b) { return lam[a] < lam[b]; });
    lmin = lam.minCoeff(); lmax = lam.maxCoeff();
    while (n0 < n && lam[perm[n0]] <= NULL_RTOL * std::max(lmax, 0.0)) ++n0;
    if (n0) {
      c = lam[perm[0]];
      for (int t = 0; t < n0; ++t) { lamnull.push_back(lam[perm[t]]); dmax = std::max(dmax, lam[perm[t]] - c); }
      K = dmax > 0 ? KN : 0;
      dpow.assign(K + 1, std::vector<double>(n0, 1.0));
      for (int k = 1; k <= K; ++k) for (int t = 0; t < n0; ++t) dpow[k][t] = dpow[k - 1][t] * (lamnull[t] - c);
      for (int k = 0; k <= K; ++k) { for (int t = 0; t < n0; ++t) P[k] += dpow[k][t]; rows.push_back({0, n0, k, c}); }
    }
    for (int t = n0; t < n;) {
      const double l0 = lam[perm[t]]; double sum = 0; int u = t;
      while (u < n && lam[perm[u]] - l0 <= GROUP_RTOL * l0) sum += lam[perm[u++]];
      rows.push_back({t, u, 0, sum / (u - t)}); t = u;
    }
    const int nr = nnull_rows(), m = R() - nr; glam.resize(m); gcnt.resize(m);
    for (int r = 0; r < m; ++r) { glam[r] = rows[nr + r].lam; gcnt[r] = rows[nr + r].t1 - rows[nr + r].t0; }
    all_single = (gcnt == 1).all();
    run_end.assign(R(), -1);
    for (int r = R() - 1; r >= 0; --r) if (single(r)) run_end[r] = r + 1 < R() && single(r + 1) ? run_end[r + 1] : r + 1;
    build_lr();
  }
  // Moment rows: the null rows, then either the non-null rows or (lr) K compressed rows T M over them. f(h, lam) of
  // the three weight sets is, on the non-null rows, sum_k f(h, jlam_k) T(k, r) to LR_TOL at every h (interpolative
  // decomposition on skeleton eigenvalues jlam): grid and Profile weigh K moments instead of one per eigenvalue
  // (GRM-like kernels: ~20 instead of ~N/2); the direct paths (wsum, expand) keep the exact rows.
  bool lr = false; ArrayXd jlam; MatrixXd T;
  int RM() const { return lr ? nnull_rows() + (int)jlam.size() : R(); }
  MatrixXd compress(const MatrixXd& M) const {   // R() x c raw moments -> RM() x c
    if (!lr) return M;
    const int nr = nnull_rows(); MatrixXd C(RM(), M.cols());
    C.topRows(nr) = M.topRows(nr); C.bottomRows(jlam.size()).noalias() = T * M.bottomRows(R() - nr);
    return C;
  }
  void build_lr() {
    const int nr = nnull_rows(), m = R() - nr;
    if (m < LR_MIN) return;
    // every gene of a run has the same eigenvalues: built once per process (Spectrum is made on the calling thread)
    static ArrayXd c_glam, c_jlam; static MatrixXd c_T; static bool c_lr = false;
    if (c_glam.size() == m && (c_glam == glam).all()) { lr = c_lr; if (lr) { jlam = c_jlam; T = c_T; } return; }
    c_glam = glam; c_lr = false;
    // weight rows at h = 0, 1 and x = log10(h / (1 - h)) on [-12, 12] (Newton's range), each scaled to l1 = 1
    std::vector<double> hs{0.0, 1.0}; const int nx = 400;
    for (int i = 0; i < nx; ++i) hs.push_back(1 / (1 + std::pow(10.0, -(-12 + 24.0 * i / (nx - 1)))));
    std::vector<ArrayXd> rowsF;
    for (double h : hs) {
      if (is_bad(h)) continue;
      const ArrayXd w = (h * glam + (1 - h)).inverse(), cw = (glam - 1) * w;
      for (const ArrayXd& f : {ArrayXd(w), ArrayXd(cw * w), ArrayXd(cw * cw * w)}) { const double s = f.abs().sum(); if (s > 0) rowsF.push_back(f / s); }
    }
    MatrixXd F(rowsF.size(), m); for (size_t i = 0; i < rowsF.size(); ++i) F.row(i) = rowsF[i].matrix().transpose();
    // skeleton eigenvalues by column-pivoted Gram-Schmidt (reorthogonalised) on the residual Rw = F - Q Q' F
    const int kmax = std::min(LR_KMAX, m / LR_GAIN); MatrixXd Rw = F, Q(F.rows(), kmax); std::vector<int> J;
    for (int k = 0; k < kmax; ++k) {
      if (Rw.rowwise().lpNorm<1>().maxCoeff() < 0.1 * LR_TOL) break;   // roundoff floor ~5e-15
      int piv; Rw.colwise().squaredNorm().maxCoeff(&piv);
      VectorXd q = Rw.col(piv);
      for (int pass = 0; pass < 2; ++pass) q -= Q.leftCols(k) * (Q.leftCols(k).transpose() * q);
      q.normalize(); Q.col(k) = q; J.push_back(piv);
      Rw.noalias() -= q * (q.transpose() * Rw);
    }
    if (J.empty() || (int)J.size() >= kmax) return;
    // T: F ~ F_J T in least squares; accepted only if every row's l1 error is below LR_TOL
    MatrixXd FJ(F.rows(), J.size()); for (size_t k = 0; k < J.size(); ++k) FJ.col(k) = F.col(J[k]);
    MatrixXd Tm = FJ.colPivHouseholderQr().solve(F);
    if ((F - FJ * Tm).rowwise().lpNorm<1>().maxCoeff() > LR_TOL) return;
    c_lr = lr = true; c_jlam.resize(J.size()); for (size_t k = 0; k < J.size(); ++k) c_jlam[k] = glam[J[k]];
    c_T = T = Tm; jlam = c_jlam;
  }
  // sum_r gcnt_r log d_r. Where every group has one contrast (GRM-like kernels), log of products of 4 (one log per
  // 4 rows; each product is in [d_min^4, d_max^4], far from under/overflow for d in [1e-60, 1e60]), else Eigen's log.
  bool all_single = false; double dlo = 0, dhi = 0;
  double logdet_rows(const ArrayXd& d) const {
    const int m = d.size(), m4 = m / 4;
    if (!all_single || m4 == 0) return (gcnt * d.log()).sum();
    const double lo = d.minCoeff(), hi = d.maxCoeff();
    if (!(lo > 1e-60 && hi < 1e60)) return (gcnt * d.log()).sum();
    const ArrayXd& D = d;
    double s = (D.segment(0, m4) * D.segment(m4, m4) * D.segment(2 * m4, m4) * D.segment(3 * m4, m4)).log().sum();
    for (int r = 4 * m4; r < m; ++r) s += std::log(D[r]);
    return s;
  }
  bool single(int r) const { return rows[r].k == 0 && rows[r].t1 - rows[r].t0 == 1; }
  // sum over contrasts [t0, t1) of (dk) u v: Eigen's vectorised reductions for long rows, scalar for short ones
  static double rowdot(const double* u, const double* v, const double* dk, int t0, int t1) {
    const int len = t1 - t0;
    if (len < 8) { double acc = 0; if (dk) for (int t = t0; t < t1; ++t) acc += dk[t] * u[t] * v[t]; else for (int t = t0; t < t1; ++t) acc += u[t] * v[t]; return acc; }
    Eigen::Map<const ArrayXd> U(u + t0, len), V(v + t0, len);
    return dk ? (Eigen::Map<const ArrayXd>(dk + t0, len) * U * V).sum() : (U * V).sum();
  }
  int R() const { return rows.size(); }
  int nnull_rows() const { return n0 ? K + 1 : 0; }
  // any(d <= 0): d is linear in lam, so its extremes decide
  bool is_bad(double h) const { return !(h * lmin + (1 - h) > 0 && h * lmax + (1 - h) > 0); }
  MatrixXd permute(const MatrixXd& M) const { MatrixXd P(M.rows(), M.cols()); for (int i = 0; i < n; ++i) P.row(i) = M.row(perm[i]); return P; }
  // moments of the pair (u, v) on every row
  void mom(const double* u, const double* v, double* out) const {
    for (int r = 0; r < R();) {
      if (run_end[r] > 0) {   // run of singleton rows: contiguous contrasts, one product each (bit-identical)
        const int e = run_end[r], t0 = rows[r].t0; for (int j = 0; j < e - r; ++j) out[r + j] = u[t0 + j] * v[t0 + j];
        r = e; continue;
      }
      const Row& q = rows[r]; out[r] = rowdot(u, v, q.k ? dpow[q.k].data() : nullptr, q.t0, q.t1); ++r;
    }
  }
  // per-contrast weights wt[t] of weight set j (0: w, 1: c w^2, 2: c^2 w^3) at h: the row value for grouped
  // contrasts, the order-K expansion for null contrasts (exact null_w where it does not hold), as wsum / mom use
  void expand(const Weights& W, int j, double h, double* wt) const {
    const ArrayXd& f = j == 0 ? W.a : j == 1 ? W.b : W.e; const int nr = nnull_rows();
    for (int r = nr; r < R(); ++r) { const double v = f[r]; for (int t = rows[r].t0; t < rows[r].t1; ++t) wt[t] = v; }
    if (!n0) return;
    if (W.null_ok) {
      for (int t = 0; t < n0; ++t) wt[t] = f[0];
      for (int k = 1; k <= K; ++k) { const double fk = f[k]; const double* dk = dpow[k].data(); for (int t = 0; t < n0; ++t) wt[t] += fk * dk[t]; }
    } else for (int t = 0; t < n0; ++t) { double w[3]; null_w(t, h, w[0], w[1], w[2]); wt[t] = w[j]; }
  }
  // null contrast t's exact weights at h
  void null_w(int t, double h, double& w, double& wb, double& we) const {
    const double cl = lamnull[t] - 1; w = 1 / (h * lamnull[t] + (1 - h)); wb = cl * w * w; we = cl * wb * cl * w;
  }
  void weights(double h, bool derivs, Weights& W) const {
    weights_rows(h, derivs, W); W.lr = lr;
    if (!lr) return;
    const int nr = nnull_rows(), K = jlam.size();
    W.ca.resize(nr + K); W.cb.setZero(nr + K); W.ce.setZero(nr + K);
    W.ca.head(nr) = W.a.head(nr); const ArrayXd w = (h * jlam + (1 - h)).inverse(); W.ca.tail(K) = w;
    if (derivs) { W.cb.head(nr) = W.b.head(nr); W.ce.head(nr) = W.e.head(nr);
                  const ArrayXd cw = (jlam - 1) * w; W.cb.tail(K) = cw * w; W.ce.tail(K) = cw * cw * w; }
  }
  void weights_rows(double h, bool derivs, Weights& W) const {
    const int R_ = R(), nr = nnull_rows();
    W.a.setZero(R_); W.b.setZero(R_); W.e.setZero(R_); W.T1 = W.T2 = W.LD = 0; W.null_ok = true;
    if (R_ > nr) {   // non-null groups, vectorised (Eigen's log)
      const int m = R_ - nr; ArrayXd &d = W.d_, &w = W.w_, &cw = W.cw_; d = h * glam + (1 - h); w = d.inverse();
      W.a.tail(m) = w; W.LD += logdet_rows(d);
      if (derivs) { cw = (glam - 1) * w; W.b.tail(m) = cw * w; W.e.tail(m) = cw * cw * w;
                    W.T1 += (gcnt * cw).sum(); W.T2 += (gcnt * cw.square()).sum(); }
    }
    if (!n0) return;
    const double d = h * c + (1 - h);
    W.null_ok = dmax == 0 || std::pow(h * dmax / d, KN + 1) <= TAYLOR_TOL;
    if (!W.null_ok) {   // sum the null contrasts one by one (callers add their pair sums directly)
      for (int t = 0; t < n0; ++t) {
        double w, wb, we; null_w(t, h, w, wb, we); const double cl = lamnull[t] - 1;
        W.LD += std::log(h * lamnull[t] + (1 - h)); W.T1 += cl * w; W.T2 += cl * w * cl * w;
      }
      return;
    }
    // f(c + delta) = sum_k f_k delta^k: w^m = d^-m sum_k C(m+k-1, k) q^k (q = -h delta / d); c(lam) = c0 + delta
    double W1[KN + 3] = {0}, W2[KN + 3] = {0}, W3[KN + 3] = {0}; const double q = -h / d, c0 = c - 1;
    double qk = 1;
    for (int k = 0; k <= K; ++k, qk *= q) { W1[k + 2] = qk / d; W2[k + 2] = (k + 1) * qk / (d * d); W3[k + 2] = 0.5 * (k + 1) * (k + 2) * qk / (d * d * d); }
    double hd = 1;
    for (int k = 0; k <= K; ++k) {   // index k + 2: W*[k + 1] and W*[k] are the k-1 and k-2 terms (0 below 0)
      const int i = k + 2;
      W.a[k] = W1[i]; W.LD += (k == 0 ? std::log(d) : ((k % 2) ? 1 : -1) * hd / k) * P[k];
      if (derivs) {
        W.b[k] = c0 * W2[i] + W2[i - 1]; W.e[k] = c0 * c0 * W3[i] + 2 * c0 * W3[i - 1] + W3[i - 2];
        W.T1 += (c0 * W1[i] + W1[i - 1]) * P[k]; W.T2 += (c0 * c0 * W2[i] + 2 * c0 * W2[i - 1] + W2[i - 2]) * P[k];
      }
      hd *= h / d;
    }
  }
  // sum_t f_j(h, lam_t) u_t v_t for the weight set j (0: w, 1: c w^2, 2: c^2 w^3), on contrasts directly
  double wsum(const Weights& W, int j, double h, const double* u, const double* v) const {
    const ArrayXd& f = j == 0 ? W.a : j == 1 ? W.b : W.e; double acc = 0;
    for (int r = 0; r < R(); ++r) {
      if (f[r] == 0) continue;
      const Row& q = rows[r]; acc += f[r] * rowdot(u, v, q.k ? dpow[q.k].data() : nullptr, q.t0, q.t1);
    }
    if (!W.null_ok) for (int t = 0; t < n0; ++t) { double w[3]; null_w(t, h, w[0], w[1], w[2]); acc += w[j] * u[t] * v[t]; }
    return acc;
  }
};

// Grid weights of a gene: row coefficients (NG x R) of w, with the null group's direct flag, and the exact
// log determinant per grid point.
struct GridW {
  MatrixXd A; std::vector<Weights> W; std::vector<char> bad; VectorXd logdet;
  GridW(const Spectrum& sp, const ArrayXd& lam) : A(NG, sp.RM()), W(NG), bad(NG), logdet(NG) {
    for (int i = 0; i < NG; ++i) {
      bad[i] = sp.is_bad(HS[i]);
      if (bad[i]) { A.row(i).setZero(); continue; }
      sp.weights(HS[i], false, W[i]); A.row(i) = W[i].mw(0).matrix().transpose();
      logdet[i] = (HS[i] * lam + (1 - HS[i])).log().sum();
    }
  }
};

// ---------------------------------------------------------------- moments of one SNP block
// Columns [X0, B_1..B_k, Y]; X0 x X0 pair moments come from the gene (MX0), pairs involving only X0 and a shared
// y once per block (MY), every other pair per SNP (Mper, rows x nper*S).
struct Block {
  const Spectrum& sp; const MatrixXd& X0; const MatrixXd& MX0; const std::vector<MatrixXd>& B; const MatrixXd& Y;
  int p0, k, N, iy, S, nper = 0; bool shared_y;
  std::vector<int> kind, slot;   // per pair: 0 = MX0, 1 = MY, 2 = Mper
  MatrixXd MY, Mper;
  const double* col(int a, int s) const { return a < p0 ? X0.col(a).data() : a < iy ? B[a - p0].col(s).data() : Y.col(shared_y ? 0 : s).data(); }
  // src: a block on the same X0 and B (the data block): pairs not involving y are copied from it (bootstrap)
  Block(const Spectrum& sp_, const MatrixXd& X0_, const MatrixXd& MX0_, const std::vector<MatrixXd>& B_, const MatrixXd& Y_, int S_, const Block* src = nullptr)
      : sp(sp_), X0(X0_), MX0(MX0_), B(B_), Y(Y_), p0(X0_.cols()), k(B_.size()), N(p0 + k + 1), iy(p0 + k), S(S_), shared_y(Y_.cols() == 1) {
    const int np = N * (N + 1) / 2; kind.resize(np); slot.resize(np); int ny = 0;
    auto shared = [&](int a) { return a < p0 || (a == iy && shared_y); };
    for (int a = 0; a < N; ++a) for (int b = a; b < N; ++b) {
      const int t = pidx(a, b, N);
      if (b < p0) { kind[t] = 0; slot[t] = pidx(a, b, p0); }
      else if (shared(a) && shared(b)) { kind[t] = 1; slot[t] = ny++; }
      else { kind[t] = 2; slot[t] = nper++; }
    }
    // raw moments (sp.R() rows) of the pairs computed here, then compressed to sp.RM() rows; pairs copied from src
    // (bootstrap) are already compressed
    MatrixXd MYr(sp.R(), ny); Mper.resize(sp.RM(), (size_t)nper * S);
    struct Todo { int a, b, s; size_t c; }; std::vector<Todo> todo;
    for (int a = 0; a < N; ++a) for (int b = a; b < N; ++b) {
      const int t = pidx(a, b, N);
      if (kind[t] == 1) sp.mom(col(a, 0), col(b, 0), MYr.col(slot[t]).data());
      else if (kind[t] == 2 && src && b < iy && src->kind[t] == 2)
        for (int s = 0; s < S; ++s) Mper.col((size_t)s * nper + slot[t]) = src->Mper.col((size_t)s * src->nper + src->slot[t]);
      else if (kind[t] == 2) for (int s = 0; s < S; ++s) todo.push_back({a, b, s, (size_t)s * nper + slot[t]});
    }
    MY = sp.compress(MYr);
    MatrixXd Mr(sp.R(), todo.size());
    for (size_t i = 0; i < todo.size(); ++i) sp.mom(col(todo[i].a, todo[i].s), col(todo[i].b, todo[i].s), Mr.col(i).data());
    if (sp.lr) Mr = sp.compress(Mr);
    for (size_t i = 0; i < todo.size(); ++i) Mper.col(todo[i].c) = Mr.col(i);
  }
  // moment column (rows) of pair (a, b) for SNP s
  const double* pm(int a, int b, int s) const {
    const int t = pidx(a, b, N);
    return kind[t] == 0 ? MX0.col(slot[t]).data() : kind[t] == 1 ? MY.col(slot[t]).data() : Mper.col((size_t)s * nper + slot[t]).data();
  }
};

static MatrixXd x0_moments(const Spectrum& sp, const MatrixXd& X0) {
  const int p0 = X0.cols(); MatrixXd M(sp.R(), p0 * (p0 + 1) / 2);
  for (int a = 0; a < p0; ++a) for (int b = a; b < p0; ++b) sp.mom(X0.col(a).data(), X0.col(b).data(), M.col(pidx(a, b, p0)).data());
  return sp.compress(M);
}

// A model of SNP s: columns cols (indices into the block's columns) and y, as moments (rows x pairs of
// [cols, y]) plus the raw columns for the direct-residual and direct-null paths.
struct Model { MatrixXd MM; std::vector<const double*> z; };   // z: columns then y
static Model make_model(const Block& bl, int s, const std::vector<int>& cols) {
  const int p = cols.size(), Nm = p + 1; Model m; m.MM.resize(bl.sp.RM(), Nm * (Nm + 1) / 2);
  auto c = [&](int a) { return a < p ? cols[a] : bl.iy; };
  for (int a = 0; a < Nm; ++a) {
    m.z.push_back(bl.col(c(a), s));
    for (int b = a; b < Nm; ++b) m.MM.col(pidx(a, b, Nm)) = Eigen::Map<const VectorXd>(bl.pm(c(a), c(b), s), bl.sp.RM());
  }
  return m;
}

// LDLT (pivoted) whose solve treats a column as absent when its pivot is negligible relative to its own
// weighted norm (D_i / A_ii < COLLINEAR: 1 - R^2 of the column on the earlier ones below 1e-14). A plain
// LDLT only drops exactly zero pivots; for duplicated / collinear columns the pivot is exactly zero or rounding
// noise, and with noise b runs to ~1/eps along the null direction and the residual loses its digits. The
// ratio is scale-free, so badly scaled but independent columns (raw-scale covariates) are untouched. 1e-14 (not
// 1e-12): at 1 - R^2 = 1e-12 the solve is still exact and a larger tolerance dropped real information.
static const double COLLINEAR = 1e-14;
struct PinvLDLT {
  Eigen::LDLT<MatrixXd> L; VectorXd d0;
  void compute(const MatrixXd& A) {
    L.compute(A); d0 = A.diagonal();
    const auto& T = L.transpositionsP(); for (int i = 0; i < T.size(); ++i) std::swap(d0[i], d0[T.coeff(i)]);
  }
  void solve(const VectorXd& rhs, VectorXd& x) const {   // x = A^+ rhs (no allocation once x has its size)
    x = rhs; const auto& T = L.transpositionsP(); const int m = x.size();
    for (int i = 0; i < m; ++i) std::swap(x[i], x[T.coeff(i)]);
    L.matrixL().solveInPlace(x);
    const VectorXd& D = L.vectorD();
    for (int i = 0; i < m; ++i) x[i] = std::fabs(D[i]) > COLLINEAR * std::fabs(d0[i]) && D[i] != 0 ? x[i] / D[i] : 0;
    L.matrixU().solveInPlace(x);
    for (int i = m - 1; i >= 0; --i) std::swap(x[i], x[T.coeff(i)]);
  }
  VectorXd solve(const VectorXd& rhs) const { VectorXd x; solve(rhs, x); return x; }
  std::vector<int> kept() const {   // original indices of the columns whose pivot is kept, increasing
    const auto& T = L.transpositionsP(); const VectorXd& D = L.vectorD(); const int m = D.size();
    std::vector<int> p(m), k; for (int i = 0; i < m; ++i) p[i] = i;
    for (int i = 0; i < m; ++i) std::swap(p[i], p[T.coeff(i)]);
    for (int i = 0; i < m; ++i) if (std::fabs(D[i]) > COLLINEAR * std::fabs(d0[i]) && D[i] != 0) k.push_back(p[i]);
    std::sort(k.begin(), k.end()); return k;
  }
};

// PinvLDLT's factorisation and pseudo-solve without Eigen's per-step GEMV overhead (small p, called per Newton
// step): Eigen's unblocked LDLT pivots on the largest *original* |diagonal| among the remaining columns (its
// diagonal is not updated before the search), so the same permutation is simulated first, then a right-looking
// LDLT (column axpys) on the permuted lower triangle. Same pivots, same keep/drop rule; rounding order differs.
struct FastLDLT {
  int m = 0; MatrixXd B; VectorXd D, d0; std::vector<int> perm; VectorXd x_;
  void compute(const MatrixXd& A) {
    m = A.rows(); perm.resize(m); D.resize(m); d0.resize(m); B.resize(m, m);
    for (int i = 0; i < m; ++i) { perm[i] = i; d0[i] = A(i, i); }
    for (int k = 0; k < m; ++k) {   // as Eigen: first index of the largest |d0| among positions k..m-1, then swap
      int bi = k; double bv = std::fabs(d0[k]);
      for (int i = k + 1; i < m; ++i) if (std::fabs(d0[i]) > bv) { bv = std::fabs(d0[i]); bi = i; }
      std::swap(perm[k], perm[bi]); std::swap(d0[k], d0[bi]);
    }
    for (int c = 0; c < m; ++c) for (int r = c; r < m; ++r) B(r, c) = A(perm[r], perm[c]);
    for (int k = 0; k < m; ++k) {
      const double dk = B(k, k); D[k] = dk; double* lk = &B(0, k);
      if (dk == 0) continue;   // Eigen: column left unscaled, and D = 0 removes it from every later update
      for (int i = k + 1; i < m; ++i) lk[i] /= dk;
      for (int j = k + 1; j < m; ++j) { const double t = lk[j] * dk; double* bj = &B(0, j); for (int i = j; i < m; ++i) bj[i] -= t * lk[i]; }
    }
  }
  void solve(const VectorXd& rhs, VectorXd& x) {   // x = A^+ rhs as PinvLDLT::solve
    x_.resize(m); for (int i = 0; i < m; ++i) x_[i] = rhs[perm[i]];
    for (int k = 0; k < m; ++k) { const double xk = x_[k]; const double* lk = &B(0, k); for (int i = k + 1; i < m; ++i) x_[i] -= lk[i] * xk; }
    for (int i = 0; i < m; ++i) x_[i] = std::fabs(D[i]) > COLLINEAR * std::fabs(d0[i]) && D[i] != 0 ? x_[i] / D[i] : 0;
    for (int k = m - 1; k >= 0; --k) { const double* lk = &B(0, k); double acc = x_[k]; for (int i = k + 1; i < m; ++i) acc -= lk[i] * x_[i]; x_[k] = acc; }
    x.resize(m); for (int i = 0; i < m; ++i) x[perm[i]] = x_[i];
  }
};

// ---------------------------------------------------------------- profile likelihood (Newton, final values)
// f = -(n/2) log(g/n) - (1/2) sum log d - n/2, with g = r'Wr, f' and f'' from Q1 = sum c w^2 r^2,
// Q2 = sum c^2 w^3 r^2 - Xv'A^-1 Xv, Xv = X' diag(c w^2) r, the trace terms sum c w and sum c^2 w^2.
// Sums come from the pair moments (MM' x row weights); r'Dr = coef . (MM' D) with coef the quadratic form of
// r = y - Xb in the pairs; with direct residuals where that cancels.
struct Profile {
  const Spectrum& sp; const int n; Weights W; MatrixXd AB, MW, A; VectorXd b, rhs, coef, Xv, tmp; ArrayXd r;
  FastLDLT L; double s = NAN; ArrayXd wt1, wt2, wr;
  // best call of the current refine (value, h, and the state wald / refine read), so the final value at the
  // best h need not be recomputed; column 0 is formed the same way in value-only and derivative calls, so the
  // saved value equals a recomputation bit for bit
  struct Snap { double h = NAN, v = NEG_INF, s = NAN; VectorXd b, rhs; MatrixXd A; } best;
  explicit Profile(const Spectrum& s_) : sp(s_), n(s_.n) {}
  void save(double h, double v) { if (!(v > best.v)) return; best.h = h; best.v = v; best.s = s; best.b = b; best.rhs = rhs; best.A = A; }
  void restore() { s = best.s; b = best.b; rhs = best.rhs; A = best.A; }
  double operator()(const Model& m, double h, double* f1 = nullptr, double* f2 = nullptr) {
    const MatrixXd& MM = m.MM; const int Nm = m.z.size(), p = Nm - 1, P2 = MM.cols();
    // derivative sums from residuals (n (2p + 4) flops) instead of two more moment GEMVs (2 R P2): GRM-like kernels
    // (R ~ n rows) with several columns, e.g. covariates; default kernels (few rows) keep the moments
    const bool dird = f1 && 2.0 * sp.RM() * P2 > 1.5 * n * (2 * p + 4); const int nc = f1 && !dird ? 3 : 1;
    if (sp.is_bad(h)) { if (f1) *f1 = *f2 = NAN; return NEG_INF; }
    sp.weights(h, f1 != nullptr, W);
    MW.resize(P2, 3);   // three GEMVs: Eigen's GEMM is 2-3x slower than them on these skinny shapes
    MW.col(0).noalias() = MM.transpose() * W.mw(0).matrix();
    if (nc == 3) { MW.col(1).noalias() = MM.transpose() * W.mw(1).matrix(); MW.col(2).noalias() = MM.transpose() * W.mw(2).matrix(); }
    if (!W.null_ok)
      for (int t = 0; t < sp.n0; ++t) {
        double w[3]; sp.null_w(t, h, w[0], w[1], w[2]);
        for (int a = 0; a < Nm; ++a) for (int e = a; e < Nm; ++e) {
          const double zz = m.z[a][t] * m.z[e][t]; const int q = pidx(a, e, Nm);
          for (int j = 0; j < nc; ++j) MW(q, j) += w[j] * zz;
        }
      }
    coef.setZero(P2); coef[pidx(p, p, Nm)] = 1;
    if (p) {
      A.resize(p, p); rhs.resize(p);
      for (int a = 0; a < p; ++a) { rhs[a] = MW(pidx(a, p, Nm), 0); for (int e = 0; e <= a; ++e) A(a, e) = A(e, a) = MW(pidx(e, a, Nm), 0); }
      L.compute(A); L.solve(rhs, b);
      for (int a = 0; a < p; ++a) { coef[pidx(a, p, Nm)] = -2 * b[a]; for (int e = a; e < p; ++e) coef[pidx(a, e, Nm)] = (a == e ? 1 : 2) * b[a] * b[e]; }
    } else b.resize(0);
    double g = coef.dot(MW.col(0));
    // the terms of g can be large with opposite signs: near-perfect fits, or b huge along a null direction of a
    // rank-deficient X (LDLT pseudo-solve); measure the cancellation against the sum of |terms|
    const bool direct = !(g > CANCEL_PROF * coef.cwiseAbs().dot(MW.col(0).cwiseAbs()));
    if (direct) {
      r = Eigen::Map<const ArrayXd>(m.z[p], n);
      for (int a = 0; a < p; ++a) r -= b[a] * Eigen::Map<const ArrayXd>(m.z[a], n);
      g = sp.wsum(W, 0, h, r.data(), r.data());
    }
    s = g / n;
    if (!(s > 0)) { if (f1) *f1 = *f2 = NAN; return POS_INF; }
    if (f1) {
      double Q1, Q2; Xv.resize(p);
      if (direct) {
        Q1 = sp.wsum(W, 1, h, r.data(), r.data()); Q2 = sp.wsum(W, 2, h, r.data(), r.data());
        for (int a = 0; a < p; ++a) Xv[a] = sp.wsum(W, 1, h, m.z[a], r.data());
      } else if (dird) {
        r = Eigen::Map<const ArrayXd>(m.z[p], n);
        for (int a = 0; a < p; ++a) r -= b[a] * Eigen::Map<const ArrayXd>(m.z[a], n);
        wt1.resize(n); wt2.resize(n); sp.expand(W, 1, h, wt1.data()); sp.expand(W, 2, h, wt2.data());
        wr = wt1 * r; Q1 = (wr * r).sum(); Q2 = (wt2 * r.square()).sum();
        for (int a = 0; a < p; ++a) Xv[a] = (Eigen::Map<const ArrayXd>(m.z[a], n) * wr).sum();
      } else {
        Q1 = coef.dot(MW.col(1)); Q2 = coef.dot(MW.col(2));
        for (int a = 0; a < p; ++a) { double x = MW(pidx(a, p, Nm), 1); for (int e = 0; e < p; ++e) x -= MW(pidx(a, e, Nm), 1) * b[e]; Xv[a] = x; }
      }
      if (p) { L.solve(Xv, tmp); Q2 -= Xv.dot(tmp); }
      *f1 = 0.5 * n * Q1 / g - 0.5 * W.T1;
      *f2 = -0.5 * n * (2 * Q2 / g - Q1 * Q1 / (g * g)) + 0.5 * W.T2;
    }
    const double val = -0.5 * n - 0.5 * (n * std::log(s) + W.LD);
    save(h, val); return val;
  }
};

struct Fit { double value = NAN, s2k = NAN, s2 = NAN; VectorXd b; bool ok = false; };

// Safeguarded Newton in x = log10(delta) around grid point `best`.
static std::pair<double, double> newton(Profile& P, const Model& m, const double* v, int best) {
  const double XCAP = 12;
  auto X_of = [&](double h) { return h <= 0 ? -XCAP : h >= 1 ? XCAP : std::max(-XCAP, std::min(XCAP, std::log10(h / (1 - h)))); };
  auto H = [](double x) { return 1 / (1 + std::pow(10.0, -x)); };
  double hb = HS[best], vb = v[best], f1, f2;
  double a = HS[std::max(0, best - 1)], c = HS[std::min(NG - 1, best + 1)];
  if (!std::isfinite(vb) || !(c > a)) return {hb, vb};
  // incumbent from Profile evaluations, not the grid value: a grid value carries the Schur-complement rounding
  // (~1e-8 in l at h -> 1 on rescaled kernels) and, when it is the larger, the fit was reported at the grid point
  // instead of the optimum. Interior points: the first Newton step evaluates the grid point itself. Boundary points
  // (h = 0, h = 1) are outside Newton's |x| <= XCAP, so they are evaluated here (a kernel scaled by 1e6 puts the
  // optimum at h = 0 and x = -12 is 1.2e-5 below it; tests/model_checks.R kernel-scale check).
  vb = best == 0 || best == NG - 1 ? P(m, hb) : NEG_INF;
  double lo = X_of(a), hi = X_of(c), x = X_of(hb);
  for (int it = 0; it < 60; ++it) {
    double h = H(x), fv = P(m, h, &f1, &f2);
    if (fv > vb) { vb = fv; hb = h; }
    double dh = L10 * h * (1 - h), d2h = L10 * (1 - 2 * h) * dh;
    double g1 = f1 * dh, g2 = f2 * dh * dh + f1 * d2h;
    if (!std::isfinite(g1)) break;
    if (g1 > 0) lo = std::max(lo, x); else hi = std::min(hi, x);
    double xn = g2 < 0 ? x - g1 / g2 : NAN;
    if (!std::isfinite(xn) || xn <= lo || xn >= hi) xn = 0.5 * (lo + hi);
    if (std::fabs(xn - x) < 1e-9 || hi - lo < 1e-10) {
      double hh = H(xn), fv2 = P(m, hh);
      if (fv2 > vb) { vb = fv2; hb = hh; }
      break;
    }
    x = xn;
  }
  return {hb, vb};
}

static int argmax(const double* v) { int b = 0; for (int i = 1; i < NG; ++i) if (v[i] > v[b]) b = i; return b; }

// Refine every local maximum of the grid values v (up to MAX_PEAKS, highest first); P is left at the best fit.
static Fit refine(Profile& P, const Model& m, const double* v) {
  std::vector<int> peaks;
  for (int i = 0; i < NG; ++i)
    if (std::isfinite(v[i]) && (i == 0 || v[i] >= v[i - 1]) && (i == NG - 1 || v[i] >= v[i + 1])) peaks.push_back(i);
  std::sort(peaks.begin(), peaks.end(), [&](int p, int q) { return v[p] > v[q]; });
  if (peaks.empty()) peaks.push_back(argmax(v));
  double hb = HS[peaks[0]], vb = NEG_INF; P.best.v = NEG_INF; P.best.h = NAN;
  for (size_t j = 0; j < peaks.size() && j < (size_t)MAX_PEAKS; ++j) {
    auto r = newton(P, m, v, peaks[j]);
    if (r.second > vb) { vb = r.second; hb = r.first; }
  }
  Fit f; if (P.best.h == hb) { P.restore(); f.value = P.best.v; } else f.value = P(m, hb);
  f.s2k = P.s * hb; f.s2 = P.s * (1 - hb); f.b = P.b;
  f.ok = std::isfinite(f.value);
  return f;
}

// ---------------------------------------------------------------- grid values
// V (S x NG) for each model of `models` (block-column indices added to X0; a zero column is left out for that
// SNP). R = moments x grid weights; the null group's direct sums are added at grid points where its
// expansion does not hold. Normal equations by the Schur complement on X0 (A00^-1 per grid point, shared),
// the k x k remainder by Cholesky; LDLT on the full system for a small pivot; direct residuals where
// rss / y'Wy < CANCEL_GRID.
// Per grid point, A00^+ = F F' with F' = D^{+1/2} L^-1 P from the pivoted LDLT (PinvLDLT's rule for dropped
// pivots; sg = sign of the kept pivot, 0 when dropped), so a' A00^+ b = (F'a) . (sg (F'b)): the per-SNP products
// become one triangular GEMM per column over a whole SNP block, and each column is transformed once for all models.
struct X0Grid { std::vector<MatrixXd> F; std::vector<std::vector<int>> perm; std::vector<VectorXd> sg; };
static X0Grid x0_grid(const Spectrum& sp, const GridW& gw, const MatrixXd& X0, const MatrixXd& MX0) {
  const int p0 = X0.cols(); X0Grid xg; xg.F.resize(NG); xg.perm.resize(NG); xg.sg.resize(NG);
  const MatrixXd R = MX0.transpose() * gw.A.transpose();
  for (int i = 0; i < NG; ++i) {
    if (gw.bad[i]) continue;
    MatrixXd A00(p0, p0);
    for (int a = 0; a < p0; ++a) for (int b = 0; b < p0; ++b) A00(a, b) = gw.W[i].null_ok ? R(pidx(a, b, p0), i) : sp.wsum(gw.W[i], 0, HS[i], X0.col(a).data(), X0.col(b).data());
    FastLDLT L; L.compute(A00);
    MatrixXd Li = MatrixXd::Identity(p0, p0);
    MatrixXd Lu = L.B.triangularView<Eigen::UnitLower>(); Lu.triangularView<Eigen::UnitLower>().solveInPlace(Li);
    xg.sg[i].resize(p0);
    for (int e = 0; e < p0; ++e) {
      const bool keep = std::fabs(L.D[e]) > COLLINEAR * std::fabs(L.d0[e]) && L.D[e] != 0;
      const double dh = keep ? 1 / std::sqrt(std::fabs(L.D[e])) : 0;
      Li.row(e) *= dh; xg.sg[i][e] = keep ? (L.D[e] > 0 ? 1 : -1) : 0;
    }
    xg.F[i] = Li.triangularView<Eigen::Lower>(); xg.perm[i] = L.perm;
  }
  return xg;
}

static double grid_direct(const Block& bl, const GridW& gw, int i, int s, const std::vector<int>& cols) {
  const int p = cols.size(), n = bl.sp.n; const double h = HS[i]; const Weights& W = gw.W[i];
  std::vector<const double*> z; for (int c : cols) z.push_back(bl.col(c, s));
  const double* y = bl.col(bl.iy, s);
  MatrixXd A(p, p); VectorXd rhs(p);
  for (int a = 0; a < p; ++a) { rhs[a] = bl.sp.wsum(W, 0, h, z[a], y); for (int e = 0; e <= a; ++e) A(a, e) = A(e, a) = bl.sp.wsum(W, 0, h, z[a], z[e]); }
  for (int a = 0; a < p; ++a) if (A(a, a) == 0) { A(a, a) = 1; rhs[a] = 0; }
  PinvLDLT L; L.compute(A); VectorXd b = L.solve(rhs); ArrayXd r = Eigen::Map<const ArrayXd>(y, n);
  for (int a = 0; a < p; ++a) r -= b[a] * Eigen::Map<const ArrayXd>(z[a], n);
  return bl.sp.wsum(W, 0, h, r.data(), r.data());
}

// y-free part of the per-SNP normal equations (transformed columns F'a_c and Schur entries per grid point): the same
// for the data and bootstrap grids of a SNP block (same X0 and B, y differs), so the bootstrap grid reuses the data
// grid's.
struct SchurCache { bool ok = false; int S = 0; std::vector<char> used; std::vector<std::vector<MatrixXd>> At; std::vector<MatrixXd> SC; };
static std::vector<MatrixXd> grid_values(const Block& bl, const GridW& gw, const X0Grid& xg, const std::vector<std::vector<int>>& models,
                                         SchurCache* cache = nullptr, bool reuse = false) {
  const Spectrum& sp = bl.sp; const int p0 = bl.p0, k = bl.k, iy = bl.iy, S = bl.S, n = sp.n, nper = bl.nper;
  const MatrixXd At = gw.A.transpose();
  MatrixXd RY = bl.MY.transpose() * At, RP = bl.Mper.transpose() * At;   // (pairs) x NG
  MatrixXd RX = bl.MX0.transpose() * At;
  for (int i = 0; i < NG; ++i) {   // null group summed directly where its expansion does not hold
    if (gw.bad[i] || gw.W[i].null_ok) continue;
    const Weights& W = gw.W[i]; const double h = HS[i];
    for (int a = 0; a < bl.N; ++a) for (int b = a; b < bl.N; ++b) {
      const int t = pidx(a, b, bl.N);
      if (bl.kind[t] == 0) RX(bl.slot[t], i) = sp.wsum(W, 0, h, bl.col(a, 0), bl.col(b, 0));
      else if (bl.kind[t] == 1) RY(bl.slot[t], i) = sp.wsum(W, 0, h, bl.col(a, 0), bl.col(b, 0));
      else for (int s = 0; s < S; ++s) RP((size_t)s * nper + bl.slot[t], i) = sp.wsum(W, 0, h, bl.col(a, s), bl.col(b, s));
    }
  }
  auto M = [&](int i, int s, int a, int b) {
    const int t = pidx(a, b, bl.N);
    return bl.kind[t] == 0 ? RX(bl.slot[t], i) : bl.kind[t] == 1 ? RY(bl.slot[t], i) : RP((size_t)s * nper + bl.slot[t], i);
  };
  // block columns used by some model
  std::vector<char> used(k, 0); for (auto& mb : models) for (int c : mb) used[c] = 1;
  const int Sy = bl.shared_y ? 1 : S;
  std::vector<MatrixXd> Ac(k), At0(k), Ap(k); MatrixXd Y0(p0, Sy), Yt, Yp;
  VectorXd q(Sy); MatrixXd U(k, S), SC0((size_t)k * k, S);   // per SNP: u_c = c_c - a_c' A00^+ r0, Schur entries (c, l <= c)
  const bool use = cache && reuse && cache->ok && cache->used == used && cache->S == S, store = cache && !reuse;
  if (store) { cache->ok = true; cache->S = S; cache->used = used; cache->At.assign(NG, std::vector<MatrixXd>(k)); cache->SC.assign(NG, MatrixXd()); }
  std::vector<MatrixXd> V(models.size(), MatrixXd(S, NG));
  std::vector<double> u(k), Sc(k * k);
  for (int i = 0; i < NG; ++i) {
    if (gw.bad[i]) { for (auto& v : V) v.col(i).setConstant(NEG_INF); continue; }
    const double ldi = gw.logdet[i]; const MatrixXd& F = xg.F[i]; const std::vector<int>& pm = xg.perm[i]; const VectorXd& sg = xg.sg[i];
    const auto Fl = F.triangularView<Eigen::Lower>();
    for (int s = 0; s < Sy; ++s) for (int e = 0; e < p0; ++e) Y0(e, s) = M(i, s, pm[e], iy);
    // p0 == 0 (one condition, no covariates): Eigen's GEMM blocking divides by the zero depth (SIGFPE on x86)
    if (p0 > 0) Yt.noalias() = Fl * Y0; else Yt.setZero(0, Sy);
    Yp = sg.asDiagonal() * Yt;
    for (int s = 0; s < Sy; ++s) q[s] = Yt.col(s).dot(Yp.col(s));
    const std::vector<MatrixXd>& At_ = use ? cache->At[i] : At0; const MatrixXd& SC = use ? cache->SC[i] : SC0;
    if (!use) {
      for (int c = 0; c < k; ++c) {
        if (!used[c]) continue;
        Ac[c].resize(p0, S); for (int s = 0; s < S; ++s) for (int e = 0; e < p0; ++e) Ac[c](e, s) = M(i, s, pm[e], p0 + c);
        if (p0 > 0) At0[c].noalias() = Fl * Ac[c]; else At0[c].setZero(0, S);
        Ap[c] = sg.asDiagonal() * At0[c];
      }
      for (int c = 0; c < k; ++c) for (int l = 0; l <= c; ++l) {
        if (!used[c] || !used[l]) continue;
        for (int s = 0; s < S; ++s) SC0(c * k + l, s) = M(i, s, p0 + c, p0 + l) - At0[c].col(s).dot(Ap[l].col(s));
      }
      if (store) { cache->At[i] = At0; cache->SC[i] = SC0; }
    }
    for (int c = 0; c < k; ++c) {
      if (!used[c]) continue;
      for (int s = 0; s < S; ++s) U(c, s) = M(i, s, p0 + c, iy) - At_[c].col(s).dot(Yp.col(bl.shared_y ? 0 : s));
    }
    for (int s = 0; s < S; ++s) {
      const double yy = M(i, s, iy, iy), qs = q[bl.shared_y ? 0 : s];
      for (size_t mi = 0; mi < models.size(); ++mi) {
        const std::vector<int>& mb = models[mi]; const int kk = mb.size();
        double rss = yy - qs; bool full = false;
        for (int j = 0; j < kk; ++j) {
          const int cj = mb[j];
          if (M(i, s, p0 + cj, p0 + cj) == 0) { for (int l = 0; l < j; ++l) Sc[j * k + l] = 0; Sc[j * k + j] = 1; u[j] = 0; continue; }   // absent column
          u[j] = U(cj, s);
          for (int l = 0; l <= j; ++l) { const int cl = mb[l]; Sc[j * k + l] = cj >= cl ? SC(cj * k + cl, s) : SC(cl * k + cj, s); }
        }
        for (int j = 0; j < kk; ++j) {   // Cholesky of the Schur complement, forward solve, rss -= |L^-1 u|^2
          double dj = Sc[j * k + j]; const double dj0 = M(i, s, p0 + mb[j], p0 + mb[j]);
          for (int l = 0; l < j; ++l) dj -= Sc[j * k + l] * Sc[j * k + l];
          if (!(dj > SCHUR_PIVOT * std::max(dj0, 1e-300))) { full = true; break; }
          const double ljj = std::sqrt(dj); Sc[j * k + j] = ljj;
          for (int r = j + 1; r < kk; ++r) { double x = Sc[r * k + j]; for (int l = 0; l < j; ++l) x -= Sc[r * k + l] * Sc[j * k + l]; Sc[r * k + j] = x / ljj; }
          double x = u[j]; for (int l = 0; l < j; ++l) x -= Sc[j * k + l] * u[l]; u[j] = x / ljj; rss -= u[j] * u[j];
        }
        if (full) {   // LDLT on the full system (pseudo-solve for collinear columns)
          const int p = p0 + kk; MatrixXd A(p, p); VectorXd rhs(p);
          auto cix = [&](int e) { return e < p0 ? e : p0 + mb[e - p0]; };
          for (int e = 0; e < p; ++e) { rhs[e] = M(i, s, cix(e), iy); for (int f = 0; f < p; ++f) A(e, f) = M(i, s, cix(e), cix(f)); }
          for (int j = 0; j < kk; ++j) if (A(p0 + j, p0 + j) == 0) { A(p0 + j, p0 + j) = 1; rhs[p0 + j] = 0; }
          PinvLDLT L; L.compute(A); rss = yy - rhs.dot(L.solve(rhs));
        }
        if (!(rss > CANCEL_GRID * yy)) {   // near-perfect fit: direct residuals
          std::vector<int> cols; for (int e = 0; e < p0; ++e) cols.push_back(e);
          for (int j = 0; j < kk; ++j) cols.push_back(p0 + mb[j]);
          rss = grid_direct(bl, gw, i, s, cols);
        }
        const double sv = rss / n;
        V[mi](s, i) = sv > 0 ? -0.5 * n - 0.5 * (n * std::log(sv) + ldi) : POS_INF;
      }
    }
  }
  return V;
}

// ---------------------------------------------------------------- rotation
// U'M with repeated rows of M (samples of one individual share a genotype; the interaction column is constant
// over the reference condition): M = Z Mu, U'M = (Z'U)' Mu; only the summation order changes.
// Threaded (nt > 1): the result's rows (contrasts) in chunks of ROT_ROWS. Eigen's GEMM gives bitwise the same rows
// for any row partition in multiples of 24 (3 x the packet size of the NEON / AVX / AVX-512 kernels),
// and UZ is summed per element in sample order, so the result equals the serial one.
static const int ROT_ROWS = 240;
static MatrixXd rotate(const Eigen::Map<MatrixXd>& U, const MatrixXd& M, int nt) {
  const int N = M.rows(), S = M.cols(), n = U.cols(), nch = (n + ROT_ROWS - 1) / ROT_ROWS;
  if (S == 0) return MatrixXd(U.cols(), 0);
  // NaN breaks the sort's strict weak ordering (undefined behaviour; libstdc++ can read out of bounds)
  if (!M.allFinite()) Rcpp::stop("non-finite genotype or term values (impute missing genotypes first)");
  const MatrixXd Mt = M.transpose();
  std::vector<int> ord(N); for (int i = 0; i < N; ++i) ord[i] = i;
  auto less = [&](int a, int b) { const double *x = Mt.col(a).data(), *y = Mt.col(b).data();
    for (int j = 0; j < S; ++j) if (x[j] != y[j]) return x[j] < y[j]; return false; };
  std::sort(ord.begin(), ord.end(), less);
  std::vector<int> cls(N); int nc = 0;
  for (int i = 0; i < N; ++i) cls[ord[i]] = (i > 0 && !less(ord[i - 1], ord[i])) ? nc - 1 : nc++;
  if (nc > 0.75 * N) {   // few repeats: plain product
    if (nt <= 1) return U.transpose() * M;
    MatrixXd R(n, S);
    par_for(nch, nt, [&](int c, int) { const int r0 = c * ROT_ROWS, h = std::min(ROT_ROWS, n - r0);
      R.middleRows(r0, h).noalias() = U.middleCols(r0, h).transpose() * M; });
    return R;
  }
  MatrixXd Mu(nc, S);
  for (int i = 0; i < N; ++i) Mu.row(cls[i]) = M.row(i);
  if (nt <= 1) {   // row slices as the threaded path (same rows bit for bit): UZ held ROT_ROWS rows at a time,
    // not n x nc (16 MB at N = 2000, per thread of suez_rotate_terms)
    MatrixXd UZ, R(n, S);
    for (int r0 = 0; r0 < n; r0 += ROT_ROWS) {
      const int h = std::min(ROT_ROWS, n - r0); UZ.setZero(h, nc);
      for (int i = 0; i < N; ++i) UZ.col(cls[i]) += U.row(i).segment(r0, h).transpose();
      R.middleRows(r0, h).noalias() = UZ * Mu;
    }
    return R;
  }
  MatrixXd UZ(n, nc), R(n, S);
  par_for(nch, nt, [&](int c, int) { const int r0 = c * ROT_ROWS, h = std::min(ROT_ROWS, n - r0);
    UZ.middleRows(r0, h).setZero();
    for (int i = 0; i < N; ++i) UZ.col(cls[i]).segment(r0, h) += U.row(i).segment(r0, h).transpose();
    R.middleRows(r0, h).noalias() = UZ.middleRows(r0, h) * Mu; });
  return R;
}

// U'M for all columns at once, in fixed 256-column chunks (independent of the moment block size). Rotating inside
// the moment blocks re-read U once per block: at N = 5000 the blocks are 16 SNPs wide and U is 200 MB.
// The default kernel's structured basis (R/lmm.R zz_contrast_basis) comes as a sparse CSC list (i, p, x, dim):
// U'M in O(nnz(U) S), nnz ~ N log2 N.
typedef Eigen::Map<const Eigen::SparseMatrix<double>> SpMap;
// With covariates projected out (R/lmm.R zz_project) the list also has groups, free, act, W: z = U'M, then in each
// tied-eigenvalue group (rows from t0) z <- (I - V T V')'z, which leaves the covariates in the rows `act` only; the
// result is the rows `free` of z, then W' z[act]. O(nnz + N p) per column instead of a dense N x N product.
struct SpBasis {
  SpMap U; struct Grp { int t0; MatrixXd V, T; }; std::vector<Grp> g;
  bool tail = false; Rcpp::IntegerVector free, act; MatrixXd W;
  explicit SpBasis(const SpMap& u) : U(u) {}
  MatrixXd cross(const MatrixXd& M) const {
    if (!tail) return U.transpose() * M;
    MatrixXd Z = U.transpose() * M;
    for (const Grp& k : g) { auto z = Z.middleRows(k.t0, k.V.rows()); const MatrixXd a = k.T.transpose() * (k.V.transpose() * z); z.noalias() -= k.V * a; }
    const int nf = free.size(), na = act.size(); MatrixXd A(na, M.cols()), R(nf + W.cols(), M.cols());
    for (int c = 0; c < M.cols(); ++c) { for (int i = 0; i < nf; ++i) R(i, c) = Z(free[i], c); for (int i = 0; i < na; ++i) A(i, c) = Z(act[i], c); }
    if (W.cols()) R.bottomRows(W.cols()).noalias() = W.transpose() * A;
    return R;
  }
};
static SpBasis sp_map(SEXP L_) {
  Rcpp::List L(L_); Rcpp::IntegerVector i = L["i"], p = L["p"], d = L["dim"]; Rcpp::NumericVector x = L["x"];
  SpBasis B(SpMap(d[0], d[1], x.size(), p.begin(), i.begin(), x.begin()));
  if (L.containsElementNamed("act")) {
    B.tail = true; B.free = L["free"]; B.act = L["act"]; B.W = Rcpp::as<MatrixXd>(L["W"]); Rcpp::List G = L["groups"];
    for (int k = 0; k < G.size(); ++k) { Rcpp::List q = G[k]; B.g.push_back({Rcpp::as<int>(q["t0"]), Rcpp::as<MatrixXd>(q["V"]), Rcpp::as<MatrixXd>(q["T"])}); }
  }
  return B;
}
static MatrixXd rotate_all(const SpBasis& U, const MatrixXd& M, int = 1) {   // O(nnz S): not threaded
  if (!M.allFinite()) Rcpp::stop("non-finite genotype or term values (impute missing genotypes first)");
  return U.cross(M);
}
// U may be a basis with covariates projected out: a standardized column (squared norm N - 1) in their span rotates to
// rounding noise, which must be an absent term, not a tested one. Same tolerance as COLLINEAR (1 - R^2). Never true
// for the full contrast basis, which keeps the norm.
static bool spanned(const MatrixXd& R, int s, int N) { return R.col(s).squaredNorm() <= COLLINEAR * (N - 1); }
static MatrixXd rotate_all(const Eigen::Map<MatrixXd>& U, const MatrixXd& M, int nt = 1) {
  MatrixXd R(U.cols(), M.cols());
  for (int c0 = 0; c0 < M.cols(); c0 += 256) {
    const int w = std::min(256, (int)M.cols() - c0); R.middleCols(c0, w) = rotate(U, M.middleCols(c0, w), nt);
  }
  return R;
}

static bool standardize(Eigen::Ref<VectorXd> x, double& sd) {
  const int n = x.size(); x.array() -= x.mean(); sd = std::sqrt(x.squaredNorm() / (n - 1));
  if (!(sd > 0)) return false;
  x /= sd; return true;
}

// GLS estimates and SEs at the fit: (X'WX)^-1 by LU on the columns the pivoted LDLT keeps; a column dropped as
// collinear gets NA (inverting the singular matrix gives NaN, or se = 0 for identified terms when e.g. an
// ancestry is absent at the locus and the local-ancestry columns are collinear).
// V (optional): the full covariance of beta, NA in the rows / columns of dropped columns.
static void wald(const Profile& P, VectorXd& beta, VectorXd& se, MatrixXd* V = nullptr) {
  const int m = P.A.rows(); PinvLDLT L; L.compute(P.A); const std::vector<int> k = L.kept(); const int nk = k.size();
  beta = se = VectorXd::Constant(m, NA_REAL);
  MatrixXd Ak(nk, nk); VectorXd rk(nk);
  for (int i = 0; i < nk; ++i) { rk[i] = P.rhs[k[i]]; for (int j = 0; j < nk; ++j) Ak(i, j) = P.A(k[i], k[j]); }
  const MatrixXd Vb = (Ak / P.s).inverse(); const VectorXd b = Vb * (rk / P.s);
  for (int i = 0; i < nk; ++i) { beta[k[i]] = b[i]; se[k[i]] = std::sqrt(Vb(i, i)); }
  if (V) { V->setConstant(m, m, NA_REAL); for (int i = 0; i < nk; ++i) for (int j = 0; j < nk; ++j) (*V)(k[i], k[j]) = Vb(i, j); }
}

// Rotated term columns made lazily in rotate_all's fixed 256-column chunks (bit-identical to rotate_all on all
// columns): a SNP block takes its columns from at most two chunks and earlier chunks are dropped, so a gene holds
// 2 x terms x (N-1) x 256 rotated values instead of terms x (N-1) x S plus full standardized copies.
struct LazyRotated {
  struct Chunk { int c0, w; std::vector<MatrixXd> R; };
  std::vector<Chunk> ch;
  // term j, columns s0 .. s0 + sb - 1 of S; load(c0, w) returns the rotated terms of columns c0 .. c0 + w - 1
  template <class F> MatrixXd cols(int j, int s0, int sb, int S, F&& load) {
    while (!ch.empty() && ch.front().c0 + ch.front().w <= s0) ch.erase(ch.begin());
    while (ch.empty() || ch.back().c0 + ch.back().w < s0 + sb) {
      const int c0 = ch.empty() ? s0 - s0 % 256 : ch.back().c0 + ch.back().w, w = std::min(256, S - c0);
      ch.push_back(Chunk{c0, w, load(c0, w)});
    }
    MatrixXd M(ch.front().R[j].rows(), sb);
    for (int sl = 0; sl < sb; ++sl)
      for (const Chunk& c : ch) if (s0 + sl < c.c0 + c.w) { M.col(sl) = c.R[j].col(s0 + sl - c.c0); break; }
    return M;
  }
};

// ---------------------------------------------------------------- input sizes and column ranks
static int n_contrasts(const Eigen::Map<MatrixXd>& U) { return U.cols(); }
static int n_contrasts(const SpBasis& U) { return U.tail ? U.free.size() + U.W.cols() : U.U.cols(); }
static int n_samples(const Eigen::Map<MatrixXd>& U) { return U.rows(); }
static int n_samples(const SpBasis& U) { return U.U.rows(); }
// Sizes of the rotated inputs; returns UX0 (n x 0 when it has no columns, whatever its row count)
template <class UT> static MatrixXd check_rotated(const UT& U, const VectorXd& lam, const VectorXd& Uy, const MatrixXd& UX0) {
  const int n = n_contrasts(U);
  if (lam.size() != n || Uy.size() != n || (UX0.cols() && UX0.rows() != n))
    Rcpp::stop("lambda (%d), Uy (%d) and UX0 (%d rows) must be rotated by U: %d contrasts", (int)lam.size(), (int)Uy.size(), (int)UX0.rows(), n);
  if (!lam.allFinite()) Rcpp::stop("lambda must be finite");
  return UX0.cols() ? UX0 : MatrixXd(n, 0);
}
// Orthonormal basis grown column by column (Gram-Schmidt, twice). add(): false, and the basis unchanged, if the column
// is zero or its residual is below RANK_TOL of its norm (1 - R^2 < 1e-8): in the span of the columns before it. An
// exactly redundant column leaves ~1e-15, so the decision does not hang on rounding (BLAS, thread count).
static const double RANK_TOL = 1e-4;
struct Basis {
  MatrixXd Q; int r = 0;
  Basis(int n, int m) : Q(n, m) {}
  bool add(VectorXd v) {
    const double n0 = v.norm(); if (!(n0 > 0)) return false;
    for (int i = 0; i < 2; ++i) v -= Q.leftCols(r) * (Q.leftCols(r).transpose() * v).eval();
    const double n1 = v.norm(); if (!(n1 > RANK_TOL * n0) || r == Q.cols()) return false;
    Q.col(r++) = v / n1; return true;
  }
};

// ---------------------------------------------------------------- fit_gene (suez_fit_gene)
// Term columns rotated once for a block of genes (suez_rotate_terms): R[j] (N-1 x SNPs of the block) for term j
// (genotype, then genotype x C_j), and this gene's columns in them (0-based). A SNP in the cis windows of several
// genes is then rotated once instead of once per gene.
struct PreRot { std::vector<Eigen::Map<const MatrixXd>> R; std::vector<int> cols; };
template <class UT>
static Rcpp::List fit_gene(const UT& U, const VectorXd& lam_, const VectorXd& Uy_, const MatrixXd& UX0_in,
                           const Eigen::Map<MatrixXd>& G, const MatrixXd& C, bool boot, int nt, bool want_cov,
                           const PreRot* pre = nullptr) {
  // columns c0 .. c0 + w - 1 of term j from pre
  auto take = [&](int j, int c0, int w) { MatrixXd M(pre->R[j].rows(), w); for (int s = 0; s < w; ++s) M.col(s) = pre->R[j].col(pre->cols[c0 + s]); return M; };
  const MatrixXd UX0_ = check_rotated(U, lam_, Uy_, UX0_in);
  if (G.rows() != n_samples(U) || (C.cols() && C.rows() != G.rows())) Rcpp::stop("G and C need one row per sample (%d)", n_samples(U));
  const int S = G.cols(), q = C.cols(), p0 = UX0_.cols(), n = Uy_.size();
  const ArrayXd lam = lam_.array();
  const Spectrum sp(lam); const GridW gw(sp, lam); Profile PR(sp);
  const MatrixXd UX0 = sp.permute(UX0_), Y1 = sp.permute(MatrixXd(Uy_));
  const MatrixXd MX0 = x0_moments(sp, UX0); const X0Grid xg = x0_grid(sp, gw, UX0, MX0);
  std::vector<int> c0(p0); for (int e = 0; e < p0; ++e) c0[e] = e;
  const std::vector<MatrixXd> none;

  Fit f0;
  { Block b0(sp, UX0, MX0, none, Y1, 1); MatrixXd V0 = grid_values(b0, gw, xg, std::vector<std::vector<int>>(1))[0];
    f0 = refine(PR, make_model(b0, 0, c0), V0.data()); }
  if (!f0.ok) Rcpp::stop("no-genotype model did not converge");
  VectorXd b0, se0; MatrixXd V0;   // want_cov: GLS fixed effects of the no-genotype model (condition curve)
  if (want_cov) wald(PR, b0, se0, &V0);

  // standardized genotype and interaction columns, made and rotated per chunk (LazyRotated)
  VectorXd gsd(S); std::vector<std::vector<bool>> iok(q, std::vector<bool>(S)); VectorXi df = VectorXi::Zero(S);
  std::vector<std::vector<double>> isd(q, std::vector<double>(S)); std::vector<bool> gin(S);   // gin: G in the span of projected covariates
  // Joint rank of [X0, G, G x C_1, ...] per SNP: with few carriers the interaction columns can be collinear together
  // although no single one is. Those in the span of the earlier columns are left out and not counted in df; the
  // interaction model's effects (gx) are then not unique (NA). C is centred: the same span given G, better scaled.
  // Screened by a Cholesky, exact Gram-Schmidt only for a small pivot.
  Basis X0b(n, p0); for (int e = 0; e < p0; ++e) X0b.add(UX0_.col(e));
  std::vector<bool> joint(S);
  auto drop_collinear = [&](std::vector<MatrixXd>& R, int c0, int w) {
    const auto Q0 = X0b.Q.leftCols(X0b.r);
    std::vector<MatrixXd> E(1 + q); MatrixXd nrm(w, 1 + q);
    for (int j = 0; j <= q; ++j) {
      E[j] = R[j];
      if (j) { const double mu = C.col(j - 1).mean(); for (int s = 0; s < w; ++s) if (iok[j - 1][c0 + s]) E[j].col(s) -= (mu * gsd[c0 + s] / isd[j - 1][c0 + s]) * R[0].col(s); }
      nrm.col(j) = E[j].colwise().squaredNorm().transpose();
      // only rounding noise left: C_j is constant among the carriers, G x C_j is in the span of G
      if (j) for (int s = 0; s < w; ++s) if (nrm(s, j) <= 1e-16 * R[j].col(s).squaredNorm()) { E[j].col(s).setZero(); nrm(s, j) = 0; }
    }
    std::vector<MatrixXd> D = E;   // residuals on X0, for the screen
    if (X0b.r) for (MatrixXd& M : D) M -= Q0 * (Q0.transpose() * M).eval();
    for (int s = 0; s < w; ++s) {
      const int t = c0 + s; MatrixXd H(1 + q, 1 + q), L = MatrixXd::Zero(1 + q, 1 + q); bool fine = true;
      for (int a = 0; a <= q; ++a) for (int b = 0; b <= a; ++b) H(a, b) = D[a].col(s).dot(D[b].col(s));
      for (int a = 0; a <= q && fine; ++a) for (int b = 0; b <= a; ++b) {
        double v = H(a, b); for (int l = 0; l < b; ++l) v -= L(a, l) * L(b, l);
        if (a == b) { const bool in = a ? iok[a - 1][t] : !gin[t]; if (in && !(v > 1e-3 * nrm(s, a))) { fine = false; break; } L(a, a) = in ? std::sqrt(v) : 0; }
        else L(a, b) = L(b, b) > 0 ? v / L(b, b) : 0;
      }
      if (fine) continue;
      Basis B(n, X0b.r + 1 + q); B.Q.leftCols(X0b.r) = Q0; B.r = X0b.r;
      if (!B.add(E[0].col(s)) && !gin[t]) { R[0].col(s).setZero(); gin[t] = true; }
      for (int j = 1; j <= q; ++j) if (iok[j - 1][t] && !B.add(E[j].col(s))) { R[j].col(s).setZero(); iok[j - 1][t] = false; --df[t]; joint[t] = true; }
    }
  };
  auto load = [&](int c0, int w) {
    std::vector<MatrixXd> R;
    MatrixXd Gc = G.middleCols(c0, w);
    for (int s = 0; s < w; ++s) standardize(Gc.col(s), gsd[c0 + s]);
    R.push_back(pre ? take(0, c0, w) : rotate_all(U, Gc, nt)); Gc.resize(0, 0);
    for (int s = 0; s < w; ++s) if (spanned(R[0], s, G.rows())) { R[0].col(s).setZero(); gin[c0 + s] = true; }
    for (int j = 0; j < q; ++j) {
      MatrixXd Ic = G.middleCols(c0, w).array().colwise() * C.col(j).array();
      for (int s = 0; s < w; ++s) { const int t = c0 + s; iok[j][t] = standardize(Ic.col(s), isd[j][t]); if (!iok[j][t]) Ic.col(s).setZero(); else ++df[t]; }
      R.push_back(pre ? take(1 + j, c0, w) : rotate_all(U, Ic, nt));
      for (int s = 0; s < w; ++s) if (iok[j][c0 + s] && spanned(R[1 + j], s, G.rows())) { R[1 + j].col(s).setZero(); iok[j][c0 + s] = false; --df[c0 + s]; }
    }
    if (q || p0) drop_collinear(R, c0, w);
    return R;
  };
  LazyRotated lr;
  std::vector<int> all(1 + q); for (int j = 0; j <= q; ++j) all[j] = j;
  const std::vector<std::vector<int>> mdata = q ? std::vector<std::vector<int>>{{0}, all} : std::vector<std::vector<int>>{{0}};
  const std::vector<std::vector<int>> mboot = q ? std::vector<std::vector<int>>{{}, {0}, all} : std::vector<std::vector<int>>{{}, {0}};
  auto cols1 = [&]() { std::vector<int> c = c0; c.push_back(p0); return c; };
  auto cols2 = [&](int s) { std::vector<int> c = cols1(); for (int j = 0; j < q; ++j) if (iok[j][s]) c.push_back(p0 + 1 + j); return c; };
  auto ok_nested = [](Fit& f, const Fit& g0) { if (!f.ok || f.value < g0.value - 1e-6) f.ok = false; };

  Rcpp::NumericMatrix out(S, 7);   // l_geno, l_interact, df, beta, se, l_boot_geno, l_boot_interact
  std::fill(out.begin(), out.end(), NA_REAL);
  // want_cov: per SNP (gx), the interaction model's per-allele effects of G, G x C_1..C_q (C as passed) and their
  // covariance (column-major k1 x k1); NA for a term dropped at that SNP, and for all if the terms are jointly collinear. With one C column,
  // b_gi = gx[, 2] and its SE = sqrt(gx[, 6]).
  const int k1g = 1 + q; Rcpp::NumericMatrix gx(want_cov ? S : 0, k1g + k1g * k1g);
  std::fill(gx.begin(), gx.end(), NA_REAL); double* GX = gx.begin();
  Rcpp::RNGScope rng;
  std::vector<int> pos(n); for (int i = 0; i < n; ++i) pos[sp.perm[i]] = i;
  const int k1 = 1 + q, nper = p0 * k1 + k1 * (k1 + 1) / 2 + k1 + p0 + 1;   // per-SNP pairs of the bootstrap block
  const int SB = std::max(16, std::min(256, (int)(MOMENT_BYTES / (8.0 * sp.RM() * nper))));
  // SNP blocks (the serial blocks, so identical results at any thread count) in waves of nt: rotation and the
  // bootstrap normals on this thread in block order (R's RNG in SNP order), the data fits and the
  // bootstrap refits of a wave's blocks in parallel. nt = 1: block by block, as before. Workers write only their own
  // rows of `out` (plain memory, no R API).
  const int nb = (S + SB - 1) / SB, wave = std::max(1, nt);
  double* O = out.begin(); auto o = [&](int s, int j) -> double& { return O[s + (size_t)S * j]; };
  std::vector<Profile> PRs(std::max(1, std::min(nt, nb)), PR);
  struct Blk { int s0 = 0, sb = 0; std::vector<MatrixXd> B; std::unique_ptr<Block> bd; SchurCache scache; std::vector<Fit> f1; MatrixXd Yb; };
  for (int b0 = 0; b0 < nb; b0 += wave) {
    const int nw = std::min(wave, nb - b0);
    std::vector<Blk> wv(nw);
    for (int w = 0; w < nw; ++w) {
      Blk& k = wv[w]; k.s0 = (b0 + w) * SB; k.sb = std::min(SB, S - k.s0); k.f1.resize(k.sb);
      for (int j = 0; j <= q; ++j) k.B.push_back(sp.permute(lr.cols(j, k.s0, k.sb, S, load)));
    }
    par_for(nw, nt, [&](int w, int t) {
      Blk& k = wv[w]; Profile& P = PRs[t]; const int s0 = k.s0, sb = k.sb;
      k.bd.reset(new Block(sp, UX0, MX0, k.B, Y1, sb)); const Block& bd = *k.bd;
      std::vector<MatrixXd> VV = grid_values(bd, gw, xg, mdata, &k.scache, false);
      for (int sl = 0; sl < sb; ++sl) {
        const int s = s0 + sl; o(s, 2) = df[s];
        VectorXd v1 = VV[0].row(sl).transpose(); k.f1[sl] = refine(P, make_model(bd, sl, cols1()), v1.data()); ok_nested(k.f1[sl], f0);
        if (!k.f1[sl].ok) continue;
        o(s, 0) = k.f1[sl].value;
        VectorXd be, se; wald(P, be, se); if (!gin[s]) { o(s, 3) = be[p0] / gsd[s]; o(s, 4) = se[p0] / gsd[s]; }
        if (df[s] > 0) {
          VectorXd v2 = VV[1].row(sl).transpose(); Fit f2 = refine(P, make_model(bd, sl, cols2(s)), v2.data()); ok_nested(f2, k.f1[sl]);
          if (f2.ok) o(s, 1) = f2.value;
          if (f2.ok && want_cov && !joint[s]) {
            VectorXd b2, s2; MatrixXd V2; wald(P, b2, s2, &V2);
            std::vector<int> ix(k1g, -1); std::vector<double> sc(k1g); if (!gin[s]) ix[0] = p0; sc[0] = gsd[s];
            int nxt = p0 + 1; for (int j = 0; j < q; ++j) if (iok[j][s]) { ix[1 + j] = nxt++; sc[1 + j] = isd[j][s]; }
            auto g = [&](int j) -> double& { return GX[s + (size_t)S * j]; };
            for (int a = 0; a < k1g; ++a) {
              if (ix[a] < 0) continue;
              g(a) = b2[ix[a]] / sc[a];
              for (int b = 0; b < k1g; ++b) if (ix[b] >= 0) g(k1g + a + k1g * b) = V2(ix[a], ix[b]) / (sc[a] * sc[b]);
            }
          }
        }
      }
    });
    if (!boot) continue;
    // bootstrap: one y per SNP, drawn in SNP order and in the original contrast order
    for (Blk& k : wv) {
      k.Yb = MatrixXd::Zero(n, k.sb);
      for (int sl = 0; sl < k.sb; ++sl) {
        const Fit& f = k.f1[sl]; if (!f.ok) continue;
        for (int i = 0; i < n; ++i) k.Yb(pos[i], sl) = std::sqrt(f.s2k * lam[i] + f.s2) * R::norm_rand();
        k.Yb.col(sl) += UX0 * f.b.head(p0) + k.B[0].col(sl) * f.b[p0];
      }
    }
    par_for(nw, nt, [&](int w, int t) {
      Blk& k = wv[w]; Profile& P = PRs[t]; const int s0 = k.s0, sb = k.sb;
      Block bb(sp, UX0, MX0, k.B, k.Yb, sb, k.bd.get());
      std::vector<MatrixXd> WW = grid_values(bb, gw, xg, mboot, &k.scache, true);
      for (int sl = 0; sl < sb; ++sl) {
        const int s = s0 + sl; if (!k.f1[sl].ok) continue;
        VectorXd v = WW[0].row(sl).transpose(); Fit g0 = refine(P, make_model(bb, sl, c0), v.data());
        if (!g0.ok) continue;
        v = WW[1].row(sl).transpose(); Fit g1 = refine(P, make_model(bb, sl, cols1()), v.data()); ok_nested(g1, g0);
        if (!g1.ok) continue;
        o(s, 5) = g1.value;
        if (df[s] > 0) {
          v = WW[2].row(sl).transpose(); Fit g2 = refine(P, make_model(bb, sl, cols2(s)), v.data()); ok_nested(g2, g1);
          if (g2.ok) o(s, 6) = g2.value;
        }
      }
    });
  }
  Rcpp::List res = Rcpp::List::create(Rcpp::Named("l0") = f0.value, Rcpp::Named("res") = out);
  if (want_cov) { res["b0"] = b0; res["V0"] = V0; res["gx"] = gx; res["s2"] = Rcpp::NumericVector::create(f0.s2k, f0.s2); }
  return res;
}

static SEXP fit_gene_call(SEXP U, SEXP lambda, SEXP Uy, SEXP UX0, SEXP G, SEXP C, SEXP boot, int nt, SEXP cov) {
  const Rcpp::NumericMatrix Gd(G);   // not copied when G is double (map_interaction_qtl); integer G is converted
  const Eigen::Map<MatrixXd> Gm(const_cast<double*>(Gd.begin()), Gd.nrow(), Gd.ncol());
  const bool wc = Rcpp::as<bool>(cov);
  if (TYPEOF(U) == VECSXP)
    return fit_gene(sp_map(U), Rcpp::as<VectorXd>(lambda), Rcpp::as<VectorXd>(Uy), Rcpp::as<MatrixXd>(UX0),
                    Gm, Rcpp::as<MatrixXd>(C), Rcpp::as<bool>(boot), nt, wc);
  // attr(G, "suez_rotated") = list(R_0, ..., R_q, cols): see PreRot (cols 1-based)
  const SEXP rot = Rf_getAttrib(G, Rf_install("suez_rotated"));
  PreRot pre;
  if (rot != R_NilValue) {
    const Rcpp::List L(rot); const int q = Rf_ncols(C), nu = Rf_ncols(U);
    if (L.size() != q + 2) Rcpp::stop("suez_rotated: need 1 + ncol(C) matrices and the column index");
    const Rcpp::IntegerVector cols(L[q + 1]);
    if (cols.size() != Gd.ncol()) Rcpp::stop("suez_rotated: one column index per SNP needed");
    for (int j = 0; j <= q; ++j) {
      const Rcpp::NumericMatrix M(L[j]);
      if (M.nrow() != nu) Rcpp::stop("suez_rotated: matrix %d has %d rows, not %d", j + 1, M.nrow(), nu);
      pre.R.emplace_back(M.begin(), M.nrow(), M.ncol());
    }
    for (int c : cols) { if (c < 1 || c > pre.R[0].cols()) Rcpp::stop("suez_rotated: column index out of range"); pre.cols.push_back(c - 1); }
  }
  return fit_gene(Rcpp::as<Eigen::Map<MatrixXd>>(U),   // U (N x N-1) used in place, not copied per gene
                  Rcpp::as<VectorXd>(lambda), Rcpp::as<VectorXd>(Uy), Rcpp::as<MatrixXd>(UX0),
                  Gm, Rcpp::as<MatrixXd>(C), Rcpp::as<bool>(boot), nt, wc, rot != R_NilValue ? &pre : nullptr);
}

// Standardized genotype and genotype x C_j columns of genotype rows `rows` (0-based; genotype: SNPs x individuals,
// integer or double, NA allowed), rotated by U (dense), on nt threads. Per 256-SNP chunk: calls imputed as
// impute_mean() (R's round(), mean of the rounded calls as rowMeans(), 0 for a SNP without calls), sample columns
// built from each sample's individual (ind, 0-based), then the same arithmetic as fit_gene's load (standardize,
// rotate_all). Only chunk-sized copies of the genotypes are made.
extern "C" SEXP suez_rotate_terms(SEXP U_, SEXP geno_, SEXP rows_, SEXP ind_, SEXP C_, SEXP threads) {
  BEGIN_RCPP
  const Eigen::Map<MatrixXd> U = Rcpp::as<Eigen::Map<MatrixXd>>(U_);
  if (!Rf_isMatrix(geno_) || (TYPEOF(geno_) != INTSXP && TYPEOF(geno_) != REALSXP))
    Rcpp::stop("suez_rotate_terms: genotype must be an integer or double matrix");
  const bool isint = TYPEOF(geno_) == INTSXP; const int* gi = isint ? INTEGER(geno_) : nullptr;
  const double* gd = isint ? nullptr : REAL(geno_); const size_t M = Rf_nrows(geno_); const int ni = Rf_ncols(geno_);
  const Rcpp::IntegerVector rows(rows_), ind(ind_);
  const MatrixXd C = Rcpp::as<MatrixXd>(C_); const int S = rows.size(), q = C.cols(), n = U.cols(), N = U.rows();
  const int nt = std::max(1, Rcpp::as<int>(threads));
  if (ind.size() != N || C.rows() != N) Rcpp::stop("suez_rotate_terms: ind, C and U need one row per sample");
  for (int i : ind) if (i < 0 || i >= ni) Rcpp::stop("suez_rotate_terms: individual index out of range");
  for (int r : rows) if (r < 0 || (size_t)r >= M) Rcpp::stop("suez_rotate_terms: genotype row out of range");
  // rotate() refuses non-finite values with Rcpp::stop, which must not run on a worker thread: checked here
  if (!C.allFinite()) Rcpp::stop("non-finite condition values");
  if (!isint) for (int r : rows) for (int i = 0; i < ni; ++i) { const double x = gd[r + M * i]; if (std::isinf(x)) Rcpp::stop("non-finite genotype values"); }
  Rcpp::List out(q + 1); std::vector<double*> P;
  for (int j = 0; j <= q; ++j) { Rcpp::NumericMatrix M(n, S); P.push_back(M.begin()); out[j] = M; }
  // 256-column chunks in parallel (each rotated serially: the same arithmetic as rotate_all at any thread count);
  // workers write disjoint columns of plain memory (no R API)
  par_for((S + 255) / 256, nt, [&](int c, int) {
    const int c0 = c * 256, w = std::min(256, S - c0); double sd;
    MatrixXd V(w, ni); Eigen::ArrayXi cnt = Eigen::ArrayXi::Zero(w);
    std::vector<long double> lsum(w, 0.0L);
    for (int i = 0; i < ni; ++i) for (int s = 0; s < w; ++s) {   // individuals outer: consecutive rows per column
      const size_t k = rows[c0 + s] + M * i;
      const bool na = isint ? gi[k] == NA_INTEGER : std::isnan(gd[k]);
      const double x = na ? NA_REAL : isint ? (double)gi[k] : std::nearbyint(gd[k]);   // R's round(): half to even
      V(s, i) = x; if (!na) { lsum[s] += x; ++cnt[s]; }
    }
    for (int s = 0; s < w; ++s) {   // rowMeans(na.rm = TRUE): long double sum / count; no calls -> 0
      const double mu = cnt[s] ? (double)(lsum[s] / cnt[s]) : 0;
      for (int i = 0; i < ni; ++i) if (std::isnan(V(s, i))) V(s, i) = mu;
    }
    MatrixXd G0(N, w); for (int s = 0; s < w; ++s) for (int i = 0; i < N; ++i) G0(i, s) = V(s, ind[i]);
    V.resize(0, 0);
    for (int j = 0; j < q; ++j) {   // interaction terms from the raw counts first, then G0 standardized in place
      MatrixXd Ic = G0.array().colwise() * C.col(j).array();
      for (int s = 0; s < w; ++s) if (!standardize(Ic.col(s), sd)) Ic.col(s).setZero();
      Eigen::Map<MatrixXd>(P[1 + j], n, S).middleCols(c0, w) = rotate_all(U, Ic, 1);
    }
    for (int s = 0; s < w; ++s) standardize(G0.col(s), sd);
    Eigen::Map<MatrixXd>(P[0], n, S).middleCols(c0, w) = rotate_all(U, G0, 1);
  });
  // the workers' freed buffers (~n x individuals each) stay with the allocator's per-thread arenas: hand them back,
  // so the main process (and the gene workers forked from it) does not carry them through the gene loop
#if defined(__GLIBC__)
  malloc_trim(0);
#elif defined(__APPLE__)
  malloc_zone_pressure_relief(nullptr, 0);
#endif
  return out;
  END_RCPP
}

extern "C" SEXP suez_fit_gene(SEXP U, SEXP lambda, SEXP Uy, SEXP UX0, SEXP G, SEXP C, SEXP boot, SEXP cov) {
  BEGIN_RCPP
  return fit_gene_call(U, lambda, Uy, UX0, G, C, boot, 1, cov);
  END_RCPP
}

// As suez_fit_gene on `threads` threads (options(suez.threads)): identical results at any thread count.
extern "C" SEXP suez_fit_gene_threads(SEXP U, SEXP lambda, SEXP Uy, SEXP UX0, SEXP G, SEXP C, SEXP boot, SEXP threads, SEXP cov) {
  BEGIN_RCPP
  return fit_gene_call(U, lambda, Uy, UX0, G, C, boot, std::max(1, Rcpp::as<int>(threads)), cov);
  END_RCPP
}

// ---------------------------------------------------------------- fit_models (suez_fit_models, local ancestry)
// Same engine: the term columns are the blocks of a Block, each model a subset of them (not nested); all
// models of a SNP block share one set of moments. As src/lmm.cpp: a zero column is left out of that SNP's
// design (npar), beta / se on the standardized scale (b of the fit, se from (X'W'X)^-1), y simulated per SNP
// under model boot_null in SNP order, then models boot_null and boot_alt refitted.
template <class UT>
static Rcpp::List fit_models(const UT& U, const VectorXd& lam_, const VectorXd& Uy_, const MatrixXd& UX0_in,
                             Rcpp::List cols, Rcpp::List models, int boot_null, int boot_alt,
                             const Rcpp::IntegerVector& cov_models, int cx) {
  const MatrixXd UX0_ = check_rotated(U, lam_, Uy_, UX0_in);
  const int n = Uy_.size(), p0 = UX0_.cols(), M = models.size(), nc = cols.size();
  if (nc == 0) Rcpp::stop("cols must not be empty");
  if (cov_models.size() && cx > p0) Rcpp::stop("cov_x0 exceeds the columns of UX0");
  const ArrayXd lam = lam_.array();
  const Spectrum sp(lam); const GridW gw(sp, lam); Profile PR(sp);
  const MatrixXd UX0 = sp.permute(UX0_), Y1 = sp.permute(MatrixXd(Uy_));
  const MatrixXd MX0 = x0_moments(sp, UX0); const X0Grid xg = x0_grid(sp, gw, UX0, MX0);
  std::vector<Eigen::Map<const MatrixXd>> C;
  for (int j = 0; j < nc; ++j) { Rcpp::NumericMatrix m = cols[j]; C.emplace_back(m.begin(), m.nrow(), m.ncol()); }
  const int S = C[0].cols();
  for (const auto& m : C) if (m.rows() != n_samples(U) || m.cols() != S) Rcpp::stop("every matrix of cols must be samples (%d) x SNPs (%d)", n_samples(U), S);
  std::vector<std::vector<int>> mods(M);
  for (int m = 0; m < M; ++m) { Rcpp::IntegerVector t = models[m]; mods[m].assign(t.begin(), t.end()); for (int j : mods[m]) if (j < 0 || j >= nc) Rcpp::stop("model %d: column index out of range", m + 1); }

  Rcpp::NumericMatrix ll(S, M); Rcpp::IntegerMatrix npar(S, M); std::fill(ll.begin(), ll.end(), NA_REAL);
  std::vector<Rcpp::NumericMatrix> beta, se;
  for (int m = 0; m < M; ++m) {
    beta.emplace_back(S, (int)mods[m].size()); se.emplace_back(S, (int)mods[m].size());
    std::fill(beta[m].begin(), beta[m].end(), NA_REAL); std::fill(se[m].begin(), se[m].end(), NA_REAL);
  }
  Rcpp::NumericMatrix lb(S, 2); std::fill(lb.begin(), lb.end(), NA_REAL);
  // cov_models: per SNP, beta of the first cx X0 columns and the covariance (column-major) of those and the model's
  // terms, standardized scale; NA for a dropped term
  std::vector<int> covi(M, -1); std::vector<Rcpp::NumericMatrix> cvm, bxm, s2m;   // s2m: sigma2_k, sigma2
  for (int i = 0; i < cov_models.size(); ++i) {
    const int m = cov_models[i], d = cx + mods[m].size(); covi[m] = i;
    cvm.emplace_back(S, d * d); bxm.emplace_back(S, cx); s2m.emplace_back(S, 2); std::fill(s2m[i].begin(), s2m[i].end(), NA_REAL);
    std::fill(cvm[i].begin(), cvm[i].end(), NA_REAL); std::fill(bxm[i].begin(), bxm[i].end(), NA_REAL);
  }
  const bool boot = boot_null >= 0;
  Rcpp::RNGScope rng;
  std::vector<int> pos(n); for (int i = 0; i < n; ++i) pos[sp.perm[i]] = i;
  const int nper = p0 * nc + nc * (nc + 1) / 2 + nc + p0 + 1;
  const int SB = std::max(16, std::min(256, (int)(MOMENT_BYTES / (8.0 * sp.RM() * nper))));
  auto load = [&](int c0, int w) {   // term columns rotated per chunk (LazyRotated)
    std::vector<MatrixXd> R; for (int j = 0; j < nc; ++j) {
      R.push_back(rotate_all(U, MatrixXd(C[j].middleCols(c0, w)))); for (int s = 0; s < w; ++s) if (spanned(R[j], s, C[j].rows())) R[j].col(s).setZero(); }
    return R; };
  LazyRotated lr;
  for (int s0 = 0; s0 < S; s0 += SB) {
    const int sb = std::min(SB, S - s0);
    std::vector<MatrixXd> B;
    for (int j = 0; j < nc; ++j) B.push_back(sp.permute(lr.cols(j, s0, sb, S, load)));
    // design of SNP sl under model m: X0 then the model's nonzero columns (src/lmm.cpp's design())
    auto design = [&](int m, int sl, std::vector<int>& use) {
      use.clear(); std::vector<int> c(p0); for (int e = 0; e < p0; ++e) c[e] = e;
      for (size_t k = 0; k < mods[m].size(); ++k) if (B[mods[m][k]].col(sl).squaredNorm() > 0) { use.push_back(k); c.push_back(p0 + mods[m][k]); }
      return c;
    };
    MatrixXd Yb; if (boot) Yb = MatrixXd::Zero(n, sb);
    std::vector<int> use;
    {
      Block bd(sp, UX0, MX0, B, Y1, sb);
      std::vector<MatrixXd> V = grid_values(bd, gw, xg, mods);
      for (int m = 0; m < M; ++m)
        for (int sl = 0; sl < sb; ++sl) {
          const int s = s0 + sl; std::vector<int> c = design(m, sl, use); npar(s, m) = use.size();
          VectorXd v = V[m].row(sl).transpose(); Fit f = refine(PR, make_model(bd, sl, c), v.data());
          if (!f.ok) continue;
          ll(s, m) = f.value;
          VectorXd be, sev; MatrixXd Vb; wald(PR, be, sev, covi[m] >= 0 ? &Vb : nullptr);
          for (size_t k = 0; k < use.size(); ++k) { beta[m](s, use[k]) = be[p0 + k]; se[m](s, use[k]) = sev[p0 + k]; }
          if (covi[m] >= 0) {
            s2m[covi[m]](s, 0) = f.s2k; s2m[covi[m]](s, 1) = f.s2;
            const int d = cx + mods[m].size(); std::vector<int> ix(d, -1);
            for (int e = 0; e < cx; ++e) { ix[e] = e; bxm[covi[m]](s, e) = be[e]; }
            for (size_t k = 0; k < use.size(); ++k) ix[cx + use[k]] = p0 + k;
            for (int a = 0; a < d; ++a) for (int b = 0; b < d; ++b)
              if (ix[a] >= 0 && ix[b] >= 0) cvm[covi[m]](s, a + d * b) = Vb(ix[a], ix[b]);
          }
          if (m == boot_null) {   // SNP order within this block; blocks in order
            for (int i = 0; i < n; ++i) Yb(pos[i], sl) = std::sqrt(f.s2k * lam[i] + f.s2) * R::norm_rand();
            for (size_t a = 0; a < c.size(); ++a) Yb.col(sl) += f.b[a] * Eigen::Map<const VectorXd>(bd.col(c[a], sl), n);
          }
        }
    }
    if (!boot) continue;
    Block bb(sp, UX0, MX0, B, Yb, sb);
    const int mm[2] = {boot_null, boot_alt};
    std::vector<MatrixXd> W = grid_values(bb, gw, xg, {mods[mm[0]], mods[mm[1]]});
    for (int a = 0; a < 2; ++a)
      for (int sl = 0; sl < sb; ++sl) {
        const int s = s0 + sl; if (ISNAN(ll(s, boot_null))) continue;
        VectorXd v = W[a].row(sl).transpose(); Fit f = refine(PR, make_model(bb, sl, design(mm[a], sl, use)), v.data());
        if (f.ok) lb(s, a) = f.value;
      }
  }
  Rcpp::List betas(M), ses(M); for (int m = 0; m < M; ++m) { betas[m] = beta[m]; ses[m] = se[m]; }
  Rcpp::List res = Rcpp::List::create(Rcpp::Named("ll") = ll, Rcpp::Named("npar") = npar, Rcpp::Named("beta") = betas, Rcpp::Named("se") = ses);
  if (boot) res["ll_boot"] = lb;
  if (cov_models.size()) {
    Rcpp::List cv(cov_models.size()), bx(cov_models.size()), s2(cov_models.size());
    for (int i = 0; i < cov_models.size(); ++i) { cv[i] = cvm[i]; bx[i] = bxm[i]; s2[i] = s2m[i]; }
    res["cov"] = cv; res["bx"] = bx; res["s2"] = s2;
  }
  return res;
}

// cov_models: 0-based model indices whose covariance is returned (with the first cov_x0 X0 columns)
extern "C" SEXP suez_fit_models(SEXP U, SEXP lambda, SEXP Uy, SEXP UX0, SEXP cols, SEXP models,
                                SEXP boot_null, SEXP boot_alt, SEXP cov_models, SEXP cov_x0) {
  BEGIN_RCPP
  const Rcpp::IntegerVector cm(cov_models); const int cx = Rcpp::as<int>(cov_x0);
  if (TYPEOF(U) == VECSXP)
    return fit_models(sp_map(U), Rcpp::as<VectorXd>(lambda), Rcpp::as<VectorXd>(Uy), Rcpp::as<MatrixXd>(UX0),
                    Rcpp::List(cols), Rcpp::List(models), Rcpp::as<int>(boot_null), Rcpp::as<int>(boot_alt), cm, cx);
  return fit_models(Rcpp::as<Eigen::Map<MatrixXd>>(U), Rcpp::as<VectorXd>(lambda), Rcpp::as<VectorXd>(Uy), Rcpp::as<MatrixXd>(UX0),
                    Rcpp::List(cols), Rcpp::List(models), Rcpp::as<int>(boot_null), Rcpp::as<int>(boot_alt), cm, cx);
  END_RCPP
}

// ---------------------------------------------------------------- estimable terms of the local-ancestry models
// Which terms of one SNP's models are estimable, from the whole design M2 = [1, C | LA | G | LA x C | G x C] (LA_1..k-1,
// G_1..k; x C_1, then x C_2, ...), not term by term: with few carriers of an ancestry its LA, G, LA x C and G x C columns
// are jointly collinear. The covariates are not looked at, so the answer is the same with or without projecting them.
//   drop  [S x terms]      column in the span of the earlier ones. The order nests every model (M0, M1, M1c, M2), so
//                          leaving these out keeps each model's span and makes its column count its rank
//   dropS [S x (1 + q)]    G_sum given M0, then G_sum x C_j given M1c (and the earlier ones)
//   ne1   [S x k]          G_a has no unique effect in M1 (it is in the span of all the other columns)
//   ne2   [S x k (1 + q)]  the same in M2, for G_1..k, then G_1..k x C_1, ...
// Every SNP is screened by a Cholesky of its Gram matrix; only a pivot below SCREEN of its column sends it to Basis.
extern "C" SEXP suez_la_rank(SEXP C_, SEXP Ls_, SEXP Gs_, SEXP Gsum_) {
  BEGIN_RCPP
  static const double SCREEN = 1e-3;
  const Rcpp::List Ls(Ls_), Gs(Gs_); const int K = Ls.size(), k = Gs.size(), T = K + k + 2;
  const MatrixXd C = Rcpp::as<MatrixXd>(C_); const int N = C.rows(), q = C.cols(), f = 1 + q;
  std::vector<Eigen::Map<MatrixXd>> X;   // terms 1..: LA, G, G_sum (term 0 = ones)
  for (int a = 0; a < K; ++a) X.push_back(Rcpp::as<Eigen::Map<MatrixXd>>(Ls[a]));
  for (int a = 0; a < k; ++a) X.push_back(Rcpp::as<Eigen::Map<MatrixXd>>(Gs[a]));
  X.push_back(Rcpp::as<Eigen::Map<MatrixXd>>(Gsum_));
  const int S = X[0].cols();
  MatrixXd F = MatrixXd::Ones(N, f); VectorXd shift(q);   // C centred and scaled: the same span given x, better scaled
  for (int j = 0; j < q; ++j) {
    const double mu = C.col(j).mean(); F.col(1 + j) = C.col(j).array() - mu;
    const double sd = std::sqrt(F.col(1 + j).squaredNorm() / N); if (sd > 0) F.col(1 + j) /= sd;
    shift[j] = sd > 0 ? mu / sd : 0;
  }
  struct Col { int t, c; };   // x_t F_c
  std::vector<Col> all; for (int c = 0; c < f; ++c) all.push_back({0, c});
  for (int c = 0; c < f; ++c) { for (int a = 0; a < K; ++a) all.push_back({1 + a, c}); for (int a = 0; a < k; ++a) all.push_back({1 + K + a, c}); }
  std::stable_sort(all.begin() + f, all.end(), [&](const Col& a, const Col& b) {   // LA | G | LA x C | G x C
    auto g = [&](const Col& z) { return 2 * (z.c > 0) + (z.t > K); }; return g(a) < g(b); });
  const int m = all.size(), m0 = f + K, m1 = m0 + k, m1c = m1 + q * K;
  std::vector<Col> chS(all.begin(), all.begin() + m0), chC(all.begin(), all.begin() + m1c);
  chS.push_back({T - 1, 0}); for (int j = 1; j < f; ++j) chC.push_back({T - 1, j});
  MatrixXd PF(N, f * (f + 1) / 2), W(N, T * (T + 1) / 2);
  for (int a = 0; a < f; ++a) for (int b = a; b < f; ++b) PF.col(pidx(a, b, f)) = F.col(a).cwiseProduct(F.col(b));
  Rcpp::LogicalMatrix drop(S, m - f), dropS(S, f), ne1(S, k), ne2(S, k * f);
  MatrixXd x(N, T), H, L(m, m); x.col(0).setOnes();
  auto screen = [&](const std::vector<Col>& ch) {   // true: every nonzero column clearly adds to the ones before
    const int M = ch.size();
    for (int i = 0; i < M; ++i) {
      for (int j = 0; j <= i; ++j) {
        double v = H(pidx(ch[i].c, ch[j].c, f), pidx(ch[i].t, ch[j].t, T)); const double g = v;
        for (int l = 0; l < j; ++l) v -= L(i, l) * L(j, l);
        if (i == j) { if (g > 0 && !(v > SCREEN * g)) return false; L(i, i) = g > 0 ? std::sqrt(v) : 0; }
        else L(i, j) = L(j, j) > 0 ? v / L(j, j) : 0;
      }
    }
    return true;
  };
  for (int s = 0; s < S; ++s) {
    for (int t = 1; t < T; ++t) x.col(t) = X[t - 1].col(s);
    for (int a = 0; a < T; ++a) for (int b = a; b < T; ++b) W.col(pidx(a, b, T)) = x.col(a).cwiseProduct(x.col(b));
    H.noalias() = PF.transpose() * W;
    auto zero = [&](const Col& z) { return !(H(pidx(z.c, z.c, f), pidx(z.t, z.t, T)) > 0); };
    for (int i = f; i < m; ++i) drop(s, i - f) = zero(all[i]);
    for (int j = 0; j < f; ++j) dropS(s, j) = zero({T - 1, j});
    if (screen(all) && screen(chS) && screen(chC)) continue;
    auto col = [&](const Col& z) { return VectorXd(x.col(z.t).cwiseProduct(F.col(z.c))); };
    Basis B(N, m); int r0 = 0, r1 = 0, r1c = 0; bool d1 = false, d2 = false;
    for (int i = 0; i < m; ++i) {
      if (i == m0) r0 = B.r; if (i == m1) r1 = B.r; if (i == m1c) r1c = B.r;
      const bool in = !B.add(col(all[i]));
      if (i >= f) drop(s, i - f) = in;
      if (in && !zero(all[i])) { d2 = true; if (i < m1) d1 = true; }
    }
    if (q == 0) r1 = r1c = B.r;
    { Basis b(N, r0 + 1); b.Q.leftCols(r0) = B.Q.leftCols(r0); b.r = r0; dropS(s, 0) = !b.add(col({T - 1, 0})); }
    if (q) {   // G_sum x C as fitted (C not centred): G_sum itself is not in M1c when an ancestry's G is left out
      Basis b(N, r1c + q); b.Q.leftCols(r1c) = B.Q.leftCols(r1c); b.r = r1c;
      for (int j = 1; j < f; ++j) dropS(s, j) = !b.add(col({T - 1, j}) + shift[j - 1] * x.col(T - 1));
    }
    // a column is not estimable if it is in the span of all the others; in the coordinates of B (r x r at most)
    auto unest = [&](int M, int r, int i0, int i1, const std::function<void(int, bool)>& set) {
      MatrixXd A(r, M); for (int c = 0; c < M; ++c) { const VectorXd z = col(all[c]); const double n0 = z.norm(); A.col(c) = B.Q.leftCols(r).transpose() * z / (n0 > 0 ? n0 : 1); }
      for (int g = i0; g < i1; ++g) { Basis b(r, r); for (int c = 0; c < M; ++c) if (c != g) b.add(A.col(c)); set(g - i0, !b.add(A.col(g))); }
    };
    if (d1) unest(m1, r1, m0, m1, [&](int g, bool v) { ne1(s, g) = v; });
    if (d2) { unest(m, B.r, m0, m1, [&](int g, bool v) { ne2(s, g) = v; }); unest(m, B.r, m1c, m, [&](int g, bool v) { ne2(s, k + g) = v; }); }
  }
  return Rcpp::List::create(Rcpp::Named("drop") = drop, Rcpp::Named("dropS") = dropS, Rcpp::Named("ne1") = ne1, Rcpp::Named("ne2") = ne2);
  END_RCPP
}

extern "C" SEXP suez_sp_crossprod(SEXP U, SEXP M) {
  BEGIN_RCPP
  const SpBasis B = sp_map(U);
  if (Rf_nrows(M) != n_samples(B)) Rcpp::stop("suez_sp_crossprod: %d rows, but the basis has %d samples", Rf_nrows(M), n_samples(B));
  return Rcpp::wrap(B.cross(Rcpp::as<Eigen::Map<MatrixXd>>(M)));
  END_RCPP
}

// ---------------------------------------------------------------- lean contrast eigen-decomposition (memory)
// Takes K1 = K H and z = u'K1 (formed by R's BLAS), forms K2[-1, -1] = K1 - 2 u z' without FMA, eigen-decomposes it
// with Eigen in place or with LAPACK's dsyevr, and returns list(vectors = H [0; V], values), values decreasing. The
// vectors use the returned N x (N-1) matrix as work space: K + K1 + U in memory. u = z = 0: plain K1[-1, -1].
#pragma clang fp contract(off)
extern "C" SEXP suez_contrast_eigen(SEXP K1_, SEXP u_, SEXP z_, SEXP lapack_) {
  BEGIN_RCPP
  const int n = Rf_nrows(K1_), m = n - 1; const bool lapack = Rf_asLogical(lapack_);
  const double *KH = REAL(K1_), *u = REAL(u_), *z = REAL(z_);
  auto K1 = [&](int i, int j) { return KH[i + (size_t)j * n]; };
  Rcpp::NumericMatrix U(n, m); double* buf = U.begin();
  VectorXd diag(m);
  if (!lapack) {
    const int off = (reinterpret_cast<std::uintptr_t>(buf) % 16) ? 1 : 0;   // A 16-byte aligned, as Eigen's MatrixXd
    Eigen::Map<MatrixXd, Eigen::Aligned16> A(buf + off, m, m);
    for (int j = 0; j < m; ++j) {   // lower triangle of K2[-1, -1], upper zero (SelfAdjointEigenSolver::compute)
      for (int i = 0; i < j; ++i) A(i, j) = 0;
      for (int i = j; i < m; ++i) A(i, j) = K1(i + 1, j + 1) - 2 * (u[i + 1] * z[j + 1]);
    }
    if (!A.allFinite()) Rcpp::stop("non-finite values in sample_kernel");
    // SelfAdjointEigenSolver::compute (Eigen 3.4) on A itself
    double scale = A.cwiseAbs().maxCoeff(); if (scale == 0) scale = 1;
    A.triangularView<Eigen::Lower>() /= scale;
    VectorXd sub(m - 1), hc(m - 1);
    // tridiagonalization_inplace_selector::run (Tridiagonalization<> needs a plain matrix type)
    Eigen::internal::tridiagonalization_inplace(A, hc);
    diag = A.diagonal(); sub = A.diagonal<-1>();
    A = Eigen::HouseholderSequence<decltype(A), VectorXd>(A, hc).setLength(m - 1).setShift(1);
    if (Eigen::internal::computeFromTridiagonal_impl(diag, sub, 30, true, A) != Eigen::Success)
      Rcpp::stop("symmetric eigen-decomposition failed (non-finite values?)");
    diag *= scale;
    for (int j = m - 1; j >= 0; --j) { std::memmove(buf + (size_t)j * n + 1, buf + off + (size_t)j * m, m * sizeof(double)); buf[(size_t)j * n] = 0; }
  } else {   // La_rs: dsyevr("V", "A", "L") on a copy of K2[-1, -1], vectors straight into rows 2..N of U (ldz = N)
    std::vector<double> A((size_t)m * m);
    for (int j = 0; j < m; ++j) for (int i = 0; i < m; ++i) A[i + (size_t)j * m] = K1(i + 1, j + 1) - 2 * (u[i + 1] * z[j + 1]);
    for (double a : A) if (!std::isfinite(a)) Rcpp::stop("non-finite values in sample_kernel");
    char jobv = 'V', range = 'A', uplo = 'L'; double vl = 0, vu = 0, abstol = 0, tmp; int il = 0, iu = 0, mf, info = 0, lwork = -1, liwork = -1, itmp;
    std::vector<int> isuppz(2 * (size_t)m);
    F77_CALL(dsyevr)(&jobv, &range, &uplo, &m, A.data(), &m, &vl, &vu, &il, &iu, &abstol, &mf, diag.data(), buf + 1, &n, isuppz.data(),
                     &tmp, &lwork, &itmp, &liwork, &info FCONE FCONE FCONE);
    lwork = (int)tmp; liwork = itmp; std::vector<double> work(lwork); std::vector<int> iwork(liwork);
    F77_CALL(dsyevr)(&jobv, &range, &uplo, &m, A.data(), &m, &vl, &vu, &il, &iu, &abstol, &mf, diag.data(), buf + 1, &n, isuppz.data(),
                     work.data(), &lwork, iwork.data(), &liwork, &info FCONE FCONE FCONE);
    if (info != 0) Rcpp::stop("error code %d from Lapack routine 'dsyevr'", info);
    for (int j = 0; j < m; ++j) buf[(size_t)j * n] = 0;
  }
  // decreasing order, as eigen(); then V - 2 outer(u, crossprod(u, V)), V = rbind(0, vectors)
  for (int j = 0; j < m / 2; ++j) std::swap_ranges(buf + (size_t)j * n, buf + (size_t)(j + 1) * n, buf + (size_t)(m - 1 - j) * n);
  std::vector<double> zv(m); const char T = 'T'; const double one = 1, zero = 0; const int ione = 1;
  F77_CALL(dgemv)(&T, &n, &m, &one, buf, &n, u, &ione, &zero, zv.data(), &ione FCONE);   // R: crossprod(u, V)
  for (int j = 0; j < m; ++j) { double* v = buf + (size_t)j * n; for (int i = 0; i < n; ++i) v[i] = v[i] - 2 * (u[i] * zv[j]); }
  return Rcpp::List::create(Rcpp::Named("vectors") = U, Rcpp::Named("values") = VectorXd(diag.reverse()));
  END_RCPP
}
