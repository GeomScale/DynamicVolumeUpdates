// Relative volume rho = vol(P ∩ {c.x <= c0}) / vol(P) of an H-polytope P = {A x <= b}.
//
// Methods (all single-threaded; the billiard-walk methods start from volesti's max-inscribed-ellipsoid rounding of P,
// which leaves rho unchanged because rho is affine invariant):
//   split  - adaptive multilevel splitting (subset simulation): N points from P_i, next threshold = empirical
//            p0-quantile of c.x, seeds = points below it, chains from the seeds repopulate P_{i+1}; the walk at each
//            level runs in coordinates whitened by the sample covariance of the previous level.
//            rho^ = (ns/N)^(k) * frac, ns = p0 N.
//   note   - the algorithm of Dynamic_Volume_Updating.pdf (Algorithm 1) with our billiard walk in place of CRHMC:
//            per level a nu*N sample of the current body, binary search for t with the U-/L-tests (r, delta, alpha,
//            nu, N = 0.1, 0.05, 0.10, 10, 125), samples reused across the probes of one search (the literal
//            reading of Remark 1 resamples per probe: counted in the 'extra' column); then each ratio re-estimated by
//            the Cousins-Vempala sliding window (window W, eps_i = eps / sqrt(#ratios)) on a fresh chain.
//   naive  - log vol(P ∩ H) - log vol(P), each by volesti volume_cooling_balls<AcceleratedBilliardWalk> (error eps)
//            after volesti's max-ellipsoid rounding of that body (as Rvolesti's rounding = "max_ellipsoid").
//   direct - plain Monte Carlo: N points from P, fraction with c.x <= c0.
//
//   hybrid - the method of the paper: a pilot splitting run (Np points, kp steps per point) fixes the thresholds;
//            then per level `chains` chains started from pilot points record the indicator after every step and
//            stop when the batch-means ESS reaches (1 - r)/(r eps_i^2), eps_i = eps / sqrt(#levels), and Rhat < Rmax.
//   repo   - re-implementation of this repository's MATLAB code (src/relative_volume.m) on the billiard walk.
//   vdirect, crhmccheck - sampler checks (volesti RDHR/CDHR/billiard direct sampling; CRHMC indicator mean and tau).
//
// Usage: relvol <case file> <method> [key=value ...]          (see README.md in this directory for every key)
//   common : seed (1), k (walk steps per recorded point, 1), burn (100), verbose (0),
//            readtime (0; 1 = print the input-reading time to stderr, which time_s excludes), readonly (0; 1 = exit
//            after reading)
//   split  : N (1000), p0 (0.1)            direct: N, k          naive: eps, walk (abw|bw|cg_cdhr|cg_ball), round (1)
//   hybrid : eps (0.1), Np (500), kp (3), chains (4), Rmax (1.05), Lmax (1e8 steps), target (pilot|rhat),
//            preround (0: rounds of sample-and-whiten before the pilot)
//   common (billiard methods): ellround (1; 0 = no volesti rounding, origin must be interior), lp (1; 0 = no LPs,
//            numeric c0 required)
//   note   : eps (0.1), W ('note' = 4 d^2 + 500, or a number), Wcap (100)
//   repo   : eps, chains (8), prefill (1), Wrepo (0 = the repository's rule), dimfac (1)
//   sampler=crhmc (hybrid, repo, crhmccheck; volesti CRHMC): kp (10), hburn (5000 steps after warm-up), cburn,
//            cweight (1 = weighted barrier, volesti's default; 0 = unweighted), creg, cthresh, box, L,
//            dimcheck (0; 1 = report rank(equalities) of the presolved body by sparse QR: slow at d ~ 1e4, untimed use)
// Output: one CSV line: case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,
//         log_rho_exact
//
// Case file: text, '#' comment lines allowed:
//   d m / A (m rows) / b / c / c0spec / log_rho_exact ('nan' if unknown)
//   c0spec is a number, or 'frac:lambda' meaning c0 = t_lo + lambda (t_hi - t_lo).
//   Shared polytope: 'poly:<file>' in place of 'd m / A / b', where <file> (relative to the case file's directory
//   unless absolute) holds 'd m / A / b' with the same '#' comments; then c / c0spec / log_rho_exact as above.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "Eigen/Eigen"
#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "generators/boost_random_number_generator.hpp"
#include "preprocess/inscribed_ellipsoid_rounding.hpp"
#include "random_walks/random_walks.hpp"
#include "volume/volume_cooling_balls.hpp"
#include "volume/volume_cooling_gaussians.hpp"
#include "lp_lib.h"

using NT = double;
using Kernel = Cartesian<NT>;
using Point = typename Kernel::Point;
using VT = Eigen::Matrix<NT, Eigen::Dynamic, 1>;
using MT = Eigen::Matrix<NT, Eigen::Dynamic, Eigen::Dynamic>;
using Hpoly = HPolytope<Point>;
using Clock = std::chrono::steady_clock;

#include "crhmc_chains.hpp"

static bool g_target_pilot = true;    // hybrid: stopping target from the pilot ratio (bias fix; default since v3, 2026-11-29)
static int g_preround = 0;            // hybrid: rounds of sample-and-whiten on P before the pilot (preround=R)
// hybrid pass-2 variants (review checks, 2026-11-29): start=fresh draws every chain's start independently of the pilot
// sample (its own descent from level 0 through the fixed thresholds, fburn steps in every body); tau0>0 or Lfix>0
// prescribe the chain lengths (no ESS stopping): L_i = tau0 (1-r)/(r eps_i^2)/m with r the pilot ratio, or Lfix;
// taufile appends per-level estimates of the indicator's autocorrelation time.
static bool g_start_fresh = false;
static long g_fburn = 0;
static double g_tau0 = 0;
static long g_Lfix = 0;
static std::string g_taufile;

static double seconds_since(Clock::time_point t0) {
  return std::chrono::duration<double>(Clock::now() - t0).count();
}

static bool g_verbose = false;
static Clock::time_point g_t0;
static void stage(std::string const& what) {
  if (g_verbose) std::cerr << "[" << seconds_since(g_t0) << " s] " << what << std::endl;
}

// ---------------------------------------------------------------------------------------------------------------
// Input

struct Case {
  int d = 0, m = 0;
  MT A;
  VT b, c;
  std::string c0spec;
  double log_rho_exact = std::numeric_limits<double>::quiet_NaN();
};

static bool read_uncommented(std::string const& file, std::stringstream& body) {
  std::ifstream in(file);
  if (!in) return false;
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line[0] == '#') continue;
    body << line << '\n';
  }
  return true;
}

static bool read_case(std::string const& file, Case& cs) {
  std::stringstream body;
  if (!read_uncommented(file, body)) return false;
  // 'poly:<file>': d m / A / b come from a shared polytope file
  std::stringstream polybody;
  std::istream* pin = &body;
  if (body >> std::ws && body.peek() == 'p') {
    std::string ref;
    body >> ref;
    if (ref.rfind("poly:", 0) != 0) return false;
    std::string pf = ref.substr(5);
    if (!pf.empty() && pf[0] != '/') {
      auto slash = file.find_last_of('/');
      if (slash != std::string::npos) pf = file.substr(0, slash + 1) + pf;
    }
    if (!read_uncommented(pf, polybody)) {
      std::cerr << "cannot read polytope " << pf << "\n";
      return false;
    }
    pin = &polybody;
  }
  if (!(*pin >> cs.d >> cs.m)) return false;
  cs.A.resize(cs.m, cs.d);
  cs.b.resize(cs.m);
  cs.c.resize(cs.d);
  for (int i = 0; i < cs.m; ++i)
    for (int j = 0; j < cs.d; ++j) *pin >> cs.A(i, j);
  for (int i = 0; i < cs.m; ++i) *pin >> cs.b(i);
  if (!*pin) return false;
  for (int j = 0; j < cs.d; ++j) body >> cs.c(j);
  std::string ex;
  body >> cs.c0spec >> ex;
  if (!body) return false;
  cs.log_rho_exact = (ex == "nan") ? std::numeric_limits<double>::quiet_NaN() : std::stod(ex);
  return true;
}

// optimum of c.x over {A x <= b} by a dense log-barrier interior-point method, started at the origin (the ellipsoid
// centre of the rounded polytope, strictly interior). lp_solve (5.5, as linked by volesti) returned UNBOUNDED /
// NUMFAILURE on the rounded d = 200 cube image, so it is not used here. Stops at duality gap m/t <= 1e-11 (1+|c.x|).
static double lp_opt(MT const& A, VT const& b, VT const& c, bool maximise) {
  int m = A.rows(), d = A.cols();
  VT cc = maximise ? VT(-c) : c;
  cc /= cc.norm();
  VT x = VT::Zero(d), s = b - A * x;
  if (s.minCoeff() <= 0) return std::numeric_limits<double>::quiet_NaN();
  auto phi = [&](VT const& xx, double t, VT& ss) {
    ss = b - A * xx;
    if (ss.minCoeff() <= 0) return std::numeric_limits<double>::infinity();
    return t * cc.dot(xx) - ss.array().log().sum();
  };
  for (double t = 1.0; ; t *= 8) {
    for (int it = 0; it < 100; ++it) {
      VT is = s.cwiseInverse();
      VT g = t * cc + A.transpose() * is;
      MT H = A.transpose() * is.cwiseAbs2().asDiagonal() * A;
      VT dx = -H.ldlt().solve(g);
      double lam2 = -g.dot(dx);
      if (lam2 / 2 <= 1e-12) break;
      double f0 = phi(x, t, s), alpha = 1;
      VT xn, sn;
      while (true) {
        xn = x + alpha * dx;
        double f1 = phi(xn, t, sn);
        if (f1 <= f0 - 0.25 * alpha * lam2) break;
        alpha *= 0.5;
        if (alpha < 1e-20) { xn = x; sn = s; break; }
      }
      x = xn;
      s = sn;
    }
    if (m / t <= 1e-11 * (1 + std::abs(cc.dot(x)))) break;
    if (t > 1e30) return std::numeric_limits<double>::quiet_NaN();
  }
  return c.dot(x);
}

// ---------------------------------------------------------------------------------------------------------------
// Billiard walk on {A w <= b} with unit rows; reflections are updated in O(m) with AA = A A^T (as volesti's ABW).
// Unlike volesti's walk, it can restart a chain from any point (needed for the splitting seeds) and counts cost.

struct Body {
  MT A;   // unit rows
  VT b;
  MT AA;
  int d = 0, m = 0;
};

static Body make_body(MT const& A, VT const& b) {
  Body B;
  B.d = A.cols();
  std::vector<int> keep;
  for (int i = 0; i < A.rows(); ++i)
    if (A.row(i).norm() > 0) keep.push_back(i);
  B.m = keep.size();
  B.A.resize(B.m, B.d);
  B.b.resize(B.m);
  for (int k = 0; k < B.m; ++k) {
    NT nr = A.row(keep[k]).norm();
    B.A.row(k) = A.row(keep[k]) / nr;
    B.b(k) = b(keep[k]) / nr;
  }
  B.AA.noalias() = B.A * B.A.transpose();
  return B;
}

struct Cost {
  unsigned long long steps = 0, reflections = 0, failures = 0;
};

struct Billiard {
  Body const* B;
  VT x, s, v, Av;
  NT L;
  unsigned rho;
  std::mt19937_64* rng;
  std::normal_distribution<NT> nd{0.0, 1.0};
  std::uniform_real_distribution<NT> ud{0.0, 1.0};
  Cost* cost;

  Billiard(Body const& body, NT L_, std::mt19937_64& r, Cost& c)
      : B(&body), L(L_), rho(1000 * body.d), rng(&r), cost(&c) {}

  void start(VT const& x0) {
    x = x0;
    s = B->b - B->A * x;
    for (int i = 0; i < s.size(); ++i) s(i) = std::max(s(i), NT(0));
  }

  void step() {
    int d = B->d, m = B->m;
    VT x0 = x, s0 = s;
    NT T = -std::log(ud(*rng)) * L;
    v.resize(d);
    for (int j = 0; j < d; ++j) v(j) = nd(*rng);
    v /= v.norm();
    Av.noalias() = B->A * v;
    unsigned it = 0;
    while (true) {
      // the facet just reflected on has A_k.v < 0 afterwards, so it is excluded automatically
      NT lam = std::numeric_limits<NT>::infinity();
      int k = -1;
      for (int i = 0; i < m; ++i) {
        if (Av(i) > 0) {
          NT l = s(i) / Av(i);
          if (l < lam) { lam = l; k = i; }
        }
      }
      if (T <= lam) {
        x.noalias() += T * v;
        s.noalias() -= T * Av;
        break;
      }
      x.noalias() += lam * v;
      s.noalias() -= lam * Av;
      s(k) = 0;
      T -= lam;
      NT a = Av(k);          // = A_k . v (unit row)
      v.noalias() -= (2 * a) * B->A.row(k).transpose();
      Av.noalias() -= (2 * a) * B->AA.col(k);
      ++cost->reflections;
      if (++it >= rho) { x = x0; s = s0; ++cost->failures; break; }
    }
    for (int i = 0; i < m; ++i) if (s(i) < 0) s(i) = 0;
    ++cost->steps;
  }
};

// ---------------------------------------------------------------------------------------------------------------
// Coordinates. Each level works in its own coordinates w with the polytope {A w <= b} and c.y = c.w + off.
// The next level's coordinates whiten the current level's sample, w = mu + Lc w', with the covariance computed in
// the current (already whitened) coordinates. That keeps it well conditioned however thin the bodies get; the
// covariance in the original coordinates is not (a 1e-10 slab has variance 1e-20 next to O(1) ones).

struct Coords {
  MT A;
  VT b, c;
  NT off = 0;
};

// new coordinates whitening pts (given in C's coordinates); pts are mapped to the new coordinates in place
static Coords whiten(Coords const& C, std::vector<VT>& pts, VT* mu_out = nullptr, MT* L_out = nullptr) {
  int d = C.A.cols(), n = pts.size();
  VT mu = VT::Zero(d);
  for (auto const& p : pts) mu += p;
  mu /= n;
  MT S = MT::Zero(d, d);
  for (auto const& p : pts) {
    VT q = p - mu;
    S.selfadjointView<Eigen::Lower>().rankUpdate(q);
  }
  S = S.selfadjointView<Eigen::Lower>();
  S /= std::max(1, n - 1);
  S.diagonal().array() += 1e-12 * S.trace() / d;   // guards n <= d only: S is O(1)-conditioned here
  Eigen::LLT<MT> llt(S);
  MT Lc = llt.matrixL();
  Coords D;
  D.A = C.A * Lc;
  D.b = C.b - C.A * mu;
  for (int i = 0; i < D.A.rows(); ++i) {
    NT nr = D.A.row(i).norm();
    if (nr > 0) { D.A.row(i) /= nr; D.b(i) /= nr; }
  }
  D.c = Lc.transpose() * C.c;
  D.off = C.off + C.c.dot(mu);
  for (auto& p : pts) p = Lc.triangularView<Eigen::Lower>().solve(p - mu);
  if (mu_out) *mu_out = mu;
  if (L_out) *L_out = Lc;
  return D;
}

// {A w <= b, c.w + off <= t}; t = +inf: no cut
static Body cut_body(Coords const& C, NT t) {
  if (!std::isfinite(t)) return make_body(C.A, C.b);
  int m = C.A.rows(), d = C.A.cols();
  MT A(m + 1, d);
  VT b(m + 1);
  A << C.A, C.c.transpose();
  b << C.b, t - C.off;
  return make_body(A, b);
}

static NT zval(Coords const& C, VT const& w) { return C.c.dot(w) + C.off; }

// N points of the body as chains from the seeds (same coordinates), k steps between recorded points
static std::vector<VT> repopulate(Body const& B, std::vector<VT> const& seeds, int N, int k, int burn,
                                  std::mt19937_64& rng, Cost& cost) {
  Billiard walk(B, 2.0 * std::sqrt(NT(B.d)), rng, cost);
  std::vector<VT> out;
  out.reserve(N);
  int ns = seeds.size();
  for (int j = 0; j < ns; ++j) {
    int cnt = N / ns + (j < N % ns ? 1 : 0);
    walk.start(seeds[j]);
    for (int q = 0; q < burn; ++q) walk.step();
    for (int q = 0; q < cnt; ++q) {
      for (int r = 0; r < k; ++r) walk.step();
      out.push_back(walk.x);
    }
  }
  return out;
}

// ---------------------------------------------------------------------------------------------------------------
// Methods. All start on the rounded polytope {A y <= b} (ellipsoid centre at the origin) with cut c.y <= t0.

struct Result {
  double log_rho = std::numeric_limits<double>::quiet_NaN();
  int levels = 0;
  double extra = 0;   // method-specific (note: literal extra points; split: last fraction; direct: count)
  Cost cost;
};

struct Rounded {
  MT A;
  VT b, c;
  NT t0;
};

static const NT INF = std::numeric_limits<NT>::infinity();

// Schedule-pass decision (Algorithm 1): with u the (ns+1)-th smallest projection, stop at c0 if u <= c0, i.e. if at
// least ns+1 points satisfy the cut; otherwise continue with the threshold u. Returns true to stop; sets t.
// Since v3 (2026-11-29); before, the pilot stopped once ns points satisfied the cut. Checked by `relvol selftest`.
static bool schedule_step(std::vector<NT> const& z, int ns, NT c0, NT& t) {
  long below = std::count_if(z.begin(), z.end(), [&](NT v) { return v <= c0; });
  if (below > ns) {
    t = c0;
    return true;
  }
  std::vector<NT> zs = z;
  std::nth_element(zs.begin(), zs.begin() + ns, zs.end());
  t = std::max(c0, zs[ns]);
  return false;
}

static Result run_split(Rounded const& R, int N, double p0, int k, int burn, std::mt19937_64& rng) {
  Result res;
  int d = R.A.cols();
  Coords C{R.A, R.b, R.c, 0};
  std::vector<VT> pts = repopulate(cut_body(C, INF), {VT::Zero(d)}, N, k, burn, rng, res.cost);
  double log_rho = 0;
  int ns = std::max(1, int(std::lround(p0 * N)));
  for (int level = 0; level < 2000; ++level) {
    std::vector<NT> z(pts.size());
    for (size_t j = 0; j < pts.size(); ++j) z[j] = zval(C, pts[j]);
    int below = std::count_if(z.begin(), z.end(), [&](NT v) { return v <= R.t0; });
    if (below >= ns) {
      double frac = double(below) / pts.size();
      log_rho += std::log(frac);
      res.levels = level + 1;
      res.extra = frac;
      break;
    }
    std::vector<int> idx(pts.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::nth_element(idx.begin(), idx.begin() + ns, idx.end(), [&](int a, int b) { return z[a] < z[b]; });
    // threshold = the (ns+1)-th smallest z: given it, the ns points below are i.i.d. uniform on the next body
    // (order statistics), so the seeds are exact starts (until 2026-11-12: midpoint of the ns-th and (ns+1)-th)
    NT t = std::max(R.t0, z[idx[ns]]);
    // level factor ns/N: with the threshold at the (ns+1)-th order statistic this is the generalized AMS estimator,
    // unbiased in the idealised model (Brehier, Gazeau, Goudenege, Lelievre, Rousset 2016) although each factor
    // alone is not (E F(z_(ns+1)) = (ns+1)/(N+1)): the number of levels is random. Checked 2026-11-12: the
    // per-level Beta mean (ns+1)/(N+1) instead (v2b) was biased by +8.7% at rho = 1e-10 (1600 runs), ns/N by -0.1%.
    log_rho += std::log(double(ns) / pts.size());
    stage("split level " + std::to_string(level) + " t=" + std::to_string(t) + " refl=" +
          std::to_string(res.cost.reflections) + " fail=" + std::to_string(res.cost.failures));
    C = whiten(C, pts);   // covariance of P_i: coordinates for P_{i+1}
    std::vector<VT> seeds;
    for (int j = 0; j < ns; ++j) seeds.push_back(pts[idx[j]]);
    pts = repopulate(cut_body(C, t), seeds, N, k, 0, rng, res.cost);
  }
  res.log_rho = log_rho;
  return res;
}

static Result run_direct(Rounded const& R, int N, int k, int burn, std::mt19937_64& rng) {
  Result res;
  int d = R.A.cols();
  Coords C{R.A, R.b, R.c, 0};
  std::vector<VT> pts = repopulate(cut_body(C, INF), {VT::Zero(d)}, N, k, burn, rng, res.cost);
  int below = 0;
  for (auto const& p : pts) below += (zval(C, p) <= R.t0);
  res.levels = 1;
  res.extra = below;
  res.log_rho = std::log(double(below) / N);   // -inf if no point fell below
  return res;
}

// --- the note's algorithm ---

struct TTest {
  bool U, L;
};

// sublist ratios of the points (nu sublists of length n) below t; U: mean <= r+delta - tq s/sqrt(nu),
// L: mean >= r + tq s/sqrt(nu)
static TTest ttests(std::vector<NT> const& z, NT t, int nu, double r, double delta, double tq, double* mean_out) {
  int n = z.size() / nu;
  std::vector<double> th(nu);
  for (int j = 0; j < nu; ++j) {
    int cnt = 0;
    for (int q = 0; q < n; ++q) cnt += (z[j * n + q] <= t);
    th[j] = double(cnt) / n;
  }
  double mean = std::accumulate(th.begin(), th.end(), 0.0) / nu, ss = 0;
  for (double v : th) ss += (v - mean) * (v - mean);
  double s = std::sqrt(ss / (nu - 1));
  if (mean_out) *mean_out = mean;
  return {mean <= r + delta - tq * s / std::sqrt(nu), mean >= r + tq * s / std::sqrt(nu)};
}

static Result run_note(Rounded const& R, double eps, long W, double Wcap, int k, int burn, std::mt19937_64& rng) {
  Result res;
  const int nu = 10, Nn = 125, NNU = nu * Nn;
  const double r = 0.1, delta = 0.05;
  const double tq = 1.383028738;   // upper 0.10 quantile of Student t, 9 d.o.f.
  int d = R.A.cols();
  // schedule: bodies by threshold, from P (t = +inf) downwards; each with its coordinates and a nu*N sample
  std::vector<NT> ts{INF};
  std::vector<Coords> Cs{Coords{R.A, R.b, R.c, 0}};
  std::vector<std::vector<VT>> samples;
  // one chain on P: sublists are consecutive blocks (as in volesti's CB)
  samples.push_back(repopulate(cut_body(Cs[0], INF), {VT::Zero(d)}, NNU, k, burn, rng, res.cost));
  double literal_extra = 0;
  for (int level = 0; level < 2000; ++level) {
    auto const& pts = samples.back();
    Coords const& C = Cs.back();
    std::vector<NT> z(pts.size());
    for (size_t j = 0; j < pts.size(); ++j) z[j] = zval(C, pts[j]);
    if (ttests(z, R.t0, nu, r, delta, tq, nullptr).L) break;   // vol(P0)/vol(P_curr) >= r: P0 is the last body
    NT lo = R.t0, hi = std::isfinite(ts.back()) ? ts.back() : *std::max_element(z.begin(), z.end());
    NT t = hi;
    int probes = 0;
    while (probes < 60) {
      t = 0.5 * (lo + hi);
      ++probes;
      double mean;
      TTest tt = ttests(z, t, nu, r, delta, tq, &mean);
      if (tt.U && tt.L) break;
      if (!tt.U && !tt.L) {   // too noisy to decide: steer by the mean
        if (mean > r + 0.5 * delta) hi = t; else lo = t;
      } else if (!tt.U) {
        hi = t;
      } else {
        lo = t;
      }
    }
    literal_extra += double(probes - 1) * NNU;   // the literal reading resamples nu*N points for every probe
    std::vector<int> below;
    for (size_t j = 0; j < pts.size(); ++j) if (z[j] <= t) below.push_back(j);
    if (below.empty()) break;
    std::vector<VT> p2 = pts;
    Coords Cn = whiten(C, p2);
    std::vector<VT> seeds;
    for (int j : below) seeds.push_back(p2[j]);
    auto next = repopulate(cut_body(Cn, t), seeds, NNU, k, 0, rng, res.cost);
    ts.push_back(t);
    Cs.push_back(Cn);
    samples.push_back(std::move(next));
  }
  // ratios vol(B_{i+1}) / vol(B_i) of consecutive bodies, then vol(P0) / vol(B_last): a fresh chain in each larger
  // body (whitened by its own sample), estimated by the sliding window
  int nratios = ts.size();
  double eps_i = eps / std::sqrt(double(nratios));
  double log_rho = 0;
  for (int i = 0; i < nratios; ++i) {
    NT t_small = (i + 1 < (int)ts.size()) ? ts[i + 1] : R.t0;
    std::vector<VT> p2 = samples[i];
    Coords Cb = whiten(Cs[i], p2);
    Body Bb = cut_body(Cb, ts[i]);
    Billiard walk(Bb, 2.0 * std::sqrt(NT(d)), rng, res.cost);
    walk.start(p2.back());
    // window of the last W running averages; min/max by monotone deques (O(1) amortised per point)
    std::deque<std::pair<long, double>> qmin, qmax;
    long count_in = 0, j = 0, cap = (long)(Wcap * W);
    double rhat = 0;
    while (true) {
      for (int q = 0; q < k; ++q) walk.step();
      ++j;
      count_in += (zval(Cb, walk.x) <= t_small);
      rhat = double(count_in) / j;
      while (!qmin.empty() && qmin.back().second >= rhat) qmin.pop_back();
      while (!qmax.empty() && qmax.back().second <= rhat) qmax.pop_back();
      qmin.emplace_back(j, rhat);
      qmax.emplace_back(j, rhat);
      while (qmin.front().first <= j - W) qmin.pop_front();
      while (qmax.front().first <= j - W) qmax.pop_front();
      if (j >= W) {
        double wmax = qmax.front().second, wmin = qmin.front().second;
        if (wmax > 0 && (wmax - wmin) / wmax <= eps_i / 2) break;
      }
      if (j >= cap) break;
    }
    log_rho += std::log(rhat);
  }
  res.levels = nratios;
  res.extra = literal_extra;
  res.log_rho = log_rho;
  return res;
}

// --- repo: a faithful re-implementation of GeomScale/MetabolicPolytopesCuttingPlanes (src/relative_volume.m,
// commit bb81848) with the billiard walk in place of CRHMC ---
//
// What is reproduced from the MATLAB code:
//  - U/L tests: nu = 10 sublists of N_utest = 320 points (3200 per sample), r = 0.1, delta = 0.05, alpha = 0.20
//    (t quantile tinv(0.8, 9) = 0.88339); sublists are consecutive blocks of the interleaved simdLen chains;
//  - Phase 1: a fresh 3200-point sample of the current body per iteration; L-test to c0, else a binary search on
//    [c0, t_curr] reusing that sample; tie rule "if ~U_pass: hi = t_mid, elseif ~L_pass: lo = t_mid"; at most 100
//    bisections; the warm-start ratio r_init is pushed into initial_ratios only when the search succeeded (or hit
//    the 1e-8 interval floor), so a failed search shifts every later warm start by one body (index misalignment);
//  - every body has its own simdLen = 8 chains, burned in for ceil(15 dim^0.52) steps, then used for both phases;
//  - Phase 2: eps_i = eps / sqrt(n + 1); running average pre-filled with round(r_init * 3200) hits out of 3200;
//    window of W = ceil(simdLen * dim^0.52) + 400 running averages (new_window.m; not 4 d^2 + 500), one value
//    pushed per chain per step; stop when (max - min) / max <= eps_i / 2 over a full window.
// Differences: billiard walk with per-body whitening (CRHMC needs none), chains of a new body start at points of the
// previous body's sample below the new threshold (CRHMC starts at its own interior point), and t_max is the sample
// maximum (the MATLAB code multiplies it by 1.01, which is not translation invariant).
// Options: prefill=0 disables the warm-start pre-fill; Wrepo=<n> overrides W; dimfac scales dim in W and burn-in.

static Result run_repo(Rounded const& R, double eps, int nch, bool prefill, long Wover, double dimfac,
                       std::mt19937_64& rng) {
  Result res;
  const int nu = 10, Nn = 320, NNU = nu * Nn, max_bisect = 100, max_anneal = 200;
  const double r = 0.1, delta = 0.05, tq = 0.8833933945;   // tinv(1 - 0.20, 9)
  int d = R.A.cols();
  double dim = dimfac * d;
  int burn = (int)std::ceil(15 * std::pow(dim, 0.52));
  long W = Wover > 0 ? Wover : (long)std::ceil(nch * std::pow(dim, 0.52)) + 400;

  struct BodyRec {
    NT t;
    Coords C;
    std::shared_ptr<Body> B;
    std::vector<Billiard> ch;
  };
  std::vector<BodyRec> bodies;
  auto make = [&](NT t, Coords const& C, std::vector<VT> const& starts) {
    BodyRec br{t, C, std::make_shared<Body>(cut_body(C, t)), {}};
    for (int q = 0; q < nch; ++q) {
      br.ch.emplace_back(*br.B, 2.0 * std::sqrt(NT(d)), rng, res.cost);
      br.ch.back().start(starts[q % starts.size()]);
      for (int s = 0; s < burn; ++s) br.ch.back().step();
    }
    bodies.push_back(std::move(br));
  };
  // ceil(n / nch) steps of all chains; points interleaved (step-major), as advance_sampler
  auto draw = [&](BodyRec& br, int n) {
    std::vector<VT> pts;
    int steps = (n + nch - 1) / nch;
    for (int s = 0; s < steps; ++s)
      for (auto& w : br.ch) { w.step(); pts.push_back(w.x); }
    return pts;
  };
  auto zs = [&](BodyRec const& br, std::vector<VT> const& pts) {
    std::vector<NT> z(pts.size());
    for (size_t j = 0; j < pts.size(); ++j) z[j] = zval(br.C, pts[j]);
    z.resize(NNU);
    return z;
  };
  int failed_searches = 0;
  // binary search of the MATLAB code; returns t and r_init (NaN = empty)
  auto bsearch = [&](std::vector<NT> const& z, NT lo, NT hi, double& rinit) {
    rinit = std::numeric_limits<double>::quiet_NaN();
    double theta = 0;
    for (int i = 0; i < max_bisect; ++i) {
      if (hi - lo < 1e-8 * std::max(std::abs(hi), NT(1))) { rinit = theta; return 0.5 * (lo + hi); }
      NT tm = 0.5 * (lo + hi);
      TTest tt = ttests(z, tm, nu, r, delta, tq, &theta);
      if (tt.U && tt.L) { rinit = theta; return tm; }
      if (!tt.U) hi = tm; else lo = tm;
    }
    ++failed_searches;
    return 0.5 * (lo + hi);
  };

  std::vector<double> init_ratios;   // pushed only when non-empty, as registry.initial_ratios
  make(INF, Coords{R.A, R.b, R.c, 0}, {VT::Zero(d)});
  std::vector<VT> pts = draw(bodies[0], NNU);
  std::vector<NT> z = zs(bodies[0], pts);
  NT t_max = *std::max_element(z.begin(), z.end());
  double theta;
  if (ttests(z, R.t0, nu, r, delta, tq, &theta).L) {
    init_ratios.push_back(theta);
  } else {
    double ri;
    NT tstar = bsearch(z, R.t0, t_max, ri);
    // index of the body whose sample is `pts` (the sampler the next iteration draws from)
    size_t cur = 0;
    auto new_body = [&](NT t, size_t from, std::vector<VT> const& from_pts) {
      std::vector<VT> p2 = from_pts;
      Coords Cn = whiten(bodies[from].C, p2);
      std::vector<VT> starts;
      for (size_t j = 0; j < p2.size(); ++j)
        if (zval(Cn, p2[j]) < t) starts.push_back(p2[j]);
      if (starts.empty()) starts.push_back(p2[0]);   // cannot happen: the search keeps t > c0 > some point
      std::shuffle(starts.begin(), starts.end(), rng);
      make(t, Cn, starts);
    };
    if (tstar < t_max - 1e-8 * std::abs(t_max)) {
      new_body(tstar, 0, pts);
      cur = bodies.size() - 1;
    }
    if (!std::isnan(ri)) init_ratios.push_back(ri);
    NT t_curr = bodies[cur].t;
    if (!std::isfinite(t_curr)) t_curr = t_max;
    bool lpass = false;
    for (int it = 0; it < max_anneal; ++it) {
      pts = draw(bodies[cur], NNU);
      z = zs(bodies[cur], pts);
      if (ttests(z, R.t0, nu, r, delta, tq, &theta).L) {
        init_ratios.push_back(theta);
        lpass = true;
        break;
      }
      NT tn = bsearch(z, R.t0, t_curr, ri);
      new_body(tn, cur, pts);
      cur = bodies.size() - 1;
      if (!std::isnan(ri)) init_ratios.push_back(ri);
      t_curr = tn;
      stage("repo body " + std::to_string(cur) + " t=" + std::to_string(tn));
    }
    if (!lpass) ++res.cost.failures;
  }
  int n = bodies.size();
  double eps_i = eps / std::sqrt(double(n + 1));
  double log_rho = 0;
  for (int i = 0; i < n; ++i) {
    BodyRec& br = bodies[i];
    NT t_in = (i + 1 < n) ? bodies[i + 1].t : R.t0;
    double count = 0, total = 0;
    if (prefill && i < (int)init_ratios.size() && init_ratios[i] > 0 && init_ratios[i] < 1) {
      count = std::round(init_ratios[i] * NNU);
      total = NNU;
    }
    std::deque<std::pair<long, double>> qmin, qmax;
    long j = 0, cap = 200000000L;
    double rhat = 0;
    bool done = false;
    while (!done) {
      for (auto& w : br.ch) {
        w.step();
        count += (zval(br.C, w.x) <= t_in);
        total += 1;
        ++j;
        rhat = count / total;
        while (!qmin.empty() && qmin.back().second >= rhat) qmin.pop_back();
        while (!qmax.empty() && qmax.back().second <= rhat) qmax.pop_back();
        qmin.emplace_back(j, rhat);
        qmax.emplace_back(j, rhat);
        while (qmin.front().first <= j - W) qmin.pop_front();
        while (qmax.front().first <= j - W) qmax.pop_front();
        if (j >= W) {
          double wmax = qmax.front().second, wmin = qmin.front().second;
          if (wmax > 0 && (wmax - wmin) / wmax <= eps_i / 2) { done = true; break; }
        }
        if (j >= cap) { ++res.cost.failures; done = true; break; }
      }
    }
    stage("repo ratio " + std::to_string(i) + " r=" + std::to_string(rhat) + " values=" + std::to_string(j));
    log_rho += std::log(std::max(rhat, 1e-300));
  }
  res.levels = n;
  res.extra = failed_searches;
  res.log_rho = log_rho;
  return res;
}

// --- hybrid: splitting's quantile schedule, then each ratio from long chains stopped by an ESS rule ---
//
// Pass 1 (pilot): splitting with Np points per level and kp steps between points. It fixes the thresholds
// t_1 > t_2 > ... (each the p0-quantile of its level's pilot sample), the per-level coordinates (whitening) and
// a stationary sample of every body P_i = P cap {c.x <= t_i}. The pilot's own estimate is discarded.
// Pass 2: for each body P_i, `nch` chains start from distinct pilot points of P_i (already uniform there, so no
// burn-in) and record the indicator c.x <= t_{i+1} (c0 for the last body) after every walk step. A level stops when
// (a) the pooled effective sample size of the indicator reaches (1 - r^)/(r^ eps_i^2), eps_i = eps / sqrt(n),
// n = number of ratios, so that the ratio's relative standard error is eps_i; and (b) the chains agree (R^ < Rmax).
// ESS per chain by batch means with batch length ~ sqrt(L). The ratio estimate is the pooled fraction.

struct ChainStat {
  long L = 0, hits = 0;
  std::vector<unsigned char> ind;
};

// ESS of one chain's indicator by batch means (batch length floor(sqrt(L))); falls back to L when var is 0
static double ess_batch_means(ChainStat const& s, double p_pool) {
  long L = s.L;
  if (L < 4) return double(L);
  long b = std::max(1L, (long)std::floor(std::sqrt(double(L))));
  long a = L / b;
  if (a < 2) return double(L);
  std::vector<double> bm(a);
  for (long q = 0; q < a; ++q) {
    long c = 0;
    for (long u = q * b; u < (q + 1) * b; ++u) c += s.ind[u];
    bm[q] = double(c) / b;
  }
  double mu = std::accumulate(bm.begin(), bm.end(), 0.0) / a, vb = 0;
  for (double v : bm) vb += (v - mu) * (v - mu);
  vb /= (a - 1);
  double vi = p_pool * (1 - p_pool);
  if (vi <= 0) return double(L);
  // integrated autocorrelation time; clamped at 1 (ESS <= L): batch-means noise could otherwise stop chains early
  double tau = std::max(b * vb / vi, 1.0);
  return double(a * b) / tau;
}

// ESS of the equally weighted pooled hit fraction of m chains of equal length: Var = (1/m^2) sum_j var_j, so
// ESS = m^2 / sum_j (1/ESS_j) = m^2 L / sum_j tau_j (since v3, 2026-11-29; before: sum_j ESS_j, which is larger
// whenever the per-chain estimates differ and is right only for an inverse-variance weighted mean)
static double ess_pooled(std::vector<ChainStat> const& st, double p_pool) {
  double inv = 0;
  for (auto const& c : st) inv += 1.0 / ess_batch_means(c, p_pool);
  return double(st.size()) * st.size() / inv;
}

static double rhat(std::vector<ChainStat> const& ch) {
  int m = ch.size();
  if (m < 2) return 1.0;
  double nmin = 1e300;
  for (auto const& c : ch) nmin = std::min(nmin, double(c.L));
  std::vector<double> mu(m), v(m);
  for (int q = 0; q < m; ++q) {
    double p = double(ch[q].hits) / ch[q].L;
    mu[q] = p;
    v[q] = p * (1 - p) * ch[q].L / std::max(1.0, double(ch[q].L - 1));
  }
  double mbar = std::accumulate(mu.begin(), mu.end(), 0.0) / m, B = 0, Wv = 0;
  for (int q = 0; q < m; ++q) { B += (mu[q] - mbar) * (mu[q] - mbar); Wv += v[q]; }
  B = nmin * B / (m - 1);
  Wv /= m;
  if (Wv <= 0) return (B <= 0) ? 1.0 : 1e9;
  double var_plus = (nmin - 1) / nmin * Wv + B / nmin;
  return std::sqrt(var_plus / Wv);
}

// integrated autocorrelation time of one chain's indicator, Geyer's initial positive sequence (centred at the chain
// mean); 1 for a constant chain
static double tau_geyer(ChainStat const& c) {
  long L = c.L;
  double mu = double(c.hits) / L;
  if (mu <= 0 || mu >= 1) return 1.0;
  auto gam = [&](long k) {
    double sacc = 0;
    for (long t = 0; t + k < L; ++t) sacc += (c.ind[t] - mu) * (c.ind[t + k] - mu);
    return sacc / L;
  };
  double g0 = gam(0), sum = 0;
  for (long k = 0; 2 * k + 1 < L / 2; ++k) {
    double G = gam(2 * k) + gam(2 * k + 1);
    if (G <= 0) break;
    sum += G;
  }
  return (-g0 + 2 * sum) / g0;
}

static Result run_hybrid(Rounded const& R, double eps, int Np, int kp, double p0, int nch, double Rmax, long Lmax,
                         int burn, std::mt19937_64& rng) {
  Result res;
  int d = R.A.cols();
  // pass 1: pilot splitting, keeping every level
  struct Level {
    Coords C;                // coordinates of this level's body
    NT t_body;               // P_i = {c.x <= t_body} (INF for P)
    NT t_next;               // threshold of the next body (or t0 for the last)
    std::vector<VT> pts;     // pilot sample of P_i, in C's coordinates
    VT mu;                   // map to the next level's coordinates, w' = Lc^{-1} (w - mu) (empty for the last)
    MT Lc;
  };
  std::vector<Level> lev;
  Coords C{R.A, R.b, R.c, 0};
  NT t_body = INF;
  // optional rounding by sampling (for ellround=0): Np points of P from the current origin, then whiten; the sample
  // mean becomes the new origin (interior). Same mechanism as the per-level whitening; rho is affine invariant.
  for (int q = 0; q < g_preround; ++q) {
    std::vector<VT> pr = repopulate(cut_body(C, INF), {VT::Zero(d)}, Np, kp, burn, rng, res.cost);
    C = whiten(C, pr);
    stage("preround " + std::to_string(q + 1) + " steps=" + std::to_string(res.cost.steps));
  }
  std::vector<VT> pts = repopulate(cut_body(C, INF), {VT::Zero(d)}, Np, kp, burn, rng, res.cost);
  int ns = std::max(1, int(std::lround(p0 * Np)));
  for (int level = 0; level < 2000; ++level) {
    std::vector<NT> z(pts.size());
    for (size_t j = 0; j < pts.size(); ++j) z[j] = zval(C, pts[j]);
    // stop iff the (ns+1)-th order statistic is <= c0: continuing then depends on that order statistic alone, so given
    // it the ns seeds stay i.i.d. uniform below it (since v3; before: stop once ns points were below c0)
    NT t;
    if (schedule_step(z, ns, R.t0, t)) {
      lev.push_back({C, t_body, R.t0, pts, VT(), MT()});
      break;
    }
    std::vector<int> idx(pts.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::nth_element(idx.begin(), idx.begin() + ns, idx.end(), [&](int a, int b) { return z[a] < z[b]; });
    // threshold t = the (ns+1)-th smallest z: given it, the ns points below are i.i.d. uniform on the next body
    // (order statistics), so the seeds are exact starts (until 2026-11-12: midpoint of the ns-th and (ns+1)-th)
    lev.push_back({C, t_body, t, pts, VT(), MT()});
    C = whiten(C, pts, &lev.back().mu, &lev.back().Lc);
    std::vector<VT> seeds;
    for (int j = 0; j < ns; ++j) seeds.push_back(pts[idx[j]]);
    pts = repopulate(cut_body(C, t), seeds, Np, kp, 0, rng, res.cost);
    t_body = t;
  }
  int n = lev.size();
  double eps_i = eps / std::sqrt(double(n));
  stage("hybrid pilot: " + std::to_string(n) + " ratios, eps_i=" + std::to_string(eps_i));
  // pass 2: ESS-stopped chains per level
  double log_rho = 0;
  long total_L = 0;
  std::vector<Body> bodies;
  if (g_start_fresh)
    for (auto const& Lv : lev) bodies.push_back(cut_body(Lv.C, Lv.t_body));
  // start=fresh: a point of P_i independent of the pilot sample (given the thresholds and coordinates): from the origin
  // of level 0, in every body k < i run fburn steps, then walk until c.x <= t_{k+1} and map to level k+1
  auto fresh_start = [&](int i) {
    VT x = VT::Zero(d);
    for (int k = 0; k < i; ++k) {
      Billiard w(bodies[k], 2.0 * std::sqrt(NT(d)), rng, res.cost);
      w.start(x);
      for (long q = 0; q < g_fburn; ++q) w.step();
      long q = 0;
      while (zval(lev[k].C, w.x) > lev[k].t_next) {
        w.step();
        if (++q > 100000000L) throw std::runtime_error("fresh start: no hit of the next body in 1e8 steps");
      }
      x = lev[k].Lc.triangularView<Eigen::Lower>().solve(w.x - lev[k].mu);
    }
    return x;
  };
  for (int i = 0; i < n; ++i) {
    Level const& Lv = lev[i];
    Body B = cut_body(Lv.C, Lv.t_body);
    NT s = Lv.t_next;
    std::vector<Billiard> walks;
    std::vector<ChainStat> st(nch);
    // distinct random starting points from the pilot sample of this body
    std::vector<int> pick(Lv.pts.size());
    std::iota(pick.begin(), pick.end(), 0);
    std::shuffle(pick.begin(), pick.end(), rng);
    for (int q = 0; q < nch; ++q) {
      walks.emplace_back(B, 2.0 * std::sqrt(NT(d)), rng, res.cost);
      if (g_start_fresh) {
        walks.back().start(fresh_start(i));
        for (long u = 0; u < g_fburn; ++u) walks.back().step();
      } else {
        walks.back().start(Lv.pts[pick[q % pick.size()]]);
      }
    }
    long block = 200;   // steps per chain before the first check; then the length doubles
    double r_hat = 0, ess = 0, rh = 0;
    // pilot ratio of this level (fraction of the pilot sample below the next threshold), used by target=pilot
    double r_pilot = 0;
    for (auto const& pp : Lv.pts) r_pilot += (zval(Lv.C, pp) <= s);
    r_pilot /= std::max<size_t>(1, Lv.pts.size());
    // prescribed length per chain (no ESS stopping)
    long Lpre = 0;
    if (g_Lfix > 0) Lpre = g_Lfix;
    else if (g_tau0 > 0) {
      double rp = (r_pilot > 0 && r_pilot < 1) ? r_pilot : p0;
      Lpre = std::max(1L, (long)std::ceil(g_tau0 * (1 - rp) / (rp * eps_i * eps_i) / nch));
    }
    if (Lpre > 0) block = Lpre;
    while (true) {
      for (int q = 0; q < nch; ++q) {
        for (long u = 0; u < block; ++u) {
          walks[q].step();
          unsigned char h = zval(Lv.C, walks[q].x) <= s;
          st[q].ind.push_back(h);
          st[q].hits += h;
          ++st[q].L;
        }
      }
      long hits = 0, L = 0;
      for (auto const& c : st) { hits += c.hits; L += c.L; }
      r_hat = double(hits) / L;
      ess = ess_pooled(st, r_hat);
      rh = rhat(st);
      double r_t = (g_target_pilot && r_pilot > 0) ? r_pilot : r_hat;   // target=pilot: no feedback from r_hat
      double need = (r_t > 0) ? (1 - r_t) / (r_t * eps_i * eps_i) : 1e300;
      if (Lpre > 0) break;   // prescribed length reached
      // a level with no hit never stops early (rho > 0; returning 0 would give relative error 1 and log 0); at Lmax it
      // is reported unresolved. Constant chains that disagree have rhat() = 1e9 and continue; all-hit chains may stop.
      if ((ess >= need && rh < Rmax && hits > 0) || st[0].L >= Lmax) break;
      // grow geometrically, but not far past the projected need
      double grow = (ess > 0 && r_hat > 0) ? std::min(1.0, std::max(0.1, need / ess - 1.0)) : 1.0;
      block = std::max(200L, (long)std::ceil(grow * st[0].L));
    }
    if (Lpre == 0 && st[0].L >= Lmax) ++res.cost.failures;   // budget cap hit: report through the failures column
    total_L += (long)st[0].L * nch;
    if (!g_taufile.empty()) {
      // tau_between: L Var_j(chain means) / (r(1-r)) (needs many chains); tau_bm, tau_geyer: means over chains
      double mbar = 0, vb = 0, tbm = 0, tg = 0;
      for (auto const& c : st) mbar += double(c.hits) / c.L;
      mbar /= nch;
      for (auto const& c : st) { double p = double(c.hits) / c.L; vb += (p - mbar) * (p - mbar); }
      vb /= std::max(1, nch - 1);
      double vi = r_hat * (1 - r_hat);
      for (auto const& c : st) { tbm += double(c.L) / ess_batch_means(c, r_hat); tg += tau_geyer(c); }
      std::ofstream tf(g_taufile, std::ios::app);
      tf << i << "," << n << "," << r_pilot << "," << r_hat << "," << st[0].L << "," << nch << ","
         << (vi > 0 ? st[0].L * vb / vi : std::numeric_limits<double>::quiet_NaN()) << "," << tbm / nch << ","
         << tg / nch << "," << (g_start_fresh ? "fresh" : "pilot") << "," << g_fburn << "\n";
    }
    stage("hybrid level " + std::to_string(i) + " r=" + std::to_string(r_hat) + " L/chain=" +
          std::to_string(st[0].L) + " ess=" + std::to_string(ess) + " Rhat=" + std::to_string(rh));
    if (r_hat <= 0) { log_rho = -INF; break; }
    log_rho += std::log(r_hat);
  }
  res.levels = n;
  res.extra = double(total_L);   // pass-2 walk steps
  res.log_rho = log_rho;
  return res;
}

// --- CRHMC (volesti) versions of hybrid and repo, on the ORIGINAL polytope (CRHMC needs no rounding) ---
//
// The body {A x <= b} (+ optional redundant box lb <= x <= ub, as given to PSM in e12) and the cut c.x <= t are passed
// to volesti's CRHMC presolve, one presolved problem and one CSIMD-chain walk per body. New bodies start at the
// presolve centre and are burned in for ceil(15 dim^0.52) steps (dim = internal dimension) before freezing, as the
// MATLAB repo does: CRHMC works in presolved slack coordinates, so seeds from the previous body are not carried over.
// Cost: res.cost.steps counts chain steps (CSIMD per walk application), comparable with the billiard methods.

struct OrigProb {
  MT A;
  VT b, c, lb, ub;
  NT t0;
  CSpMat Aeq;   // optional equalities (sparse standard form, e.g. S v = 0)
  VT beq;
};

static int g_crhmc_dim0 = -1;   // internal dimension of the uncut body; a cut adds one slack
static bool g_dimcheck = false;
static std::unique_ptr<CrhmcChains> crhmc_body(OrigProb const& P, NT t, CRNG& rng, Result& res, long burn) {
  std::unique_ptr<CrhmcChains> ch(new CrhmcChains(P.A, P.b, P.lb, P.ub, P.c, t, rng, P.Aeq.rows() ? &P.Aeq : nullptr,
                                                  P.Aeq.rows() ? &P.beq : nullptr));
  if (!ch->ok) throw std::runtime_error("crhmc presolve: " + ch->msg);
  if (!std::isfinite(t))
    stage("crhmc presolve: " + std::to_string(ch->dim_int) + " variables, " + std::to_string(ch->eq_int) +
          " equalities");
  if (g_verbose && g_dimcheck && !std::isfinite(t)) {
    // geometric dimension of the presolved body = variables - rank(equalities); compare with an exact reduction
    // (e.g. PR #520) to detect thin directions collapsed by the presolve (VOLESTI_ISSUES N16)
    Eigen::SparseMatrix<NT> At = ch->problem->Asp.transpose();
    At.makeCompressed();
    Eigen::SparseQR<Eigen::SparseMatrix<NT>, Eigen::COLAMDOrdering<int>> qr(At);
    stage("crhmc dimcheck: " + std::to_string(ch->eq_int) + " equalities of rank " + std::to_string(qr.rank()) +
          ", dimension " +
          std::to_string(ch->dim_int - (int)qr.rank()));
  }
  if (!std::isfinite(t)) g_crhmc_dim0 = ch->dim_int;
  else if (g_crhmc_dim0 > 0 && ch->dim_int < g_crhmc_dim0 + 1)   // VOLESTI_ISSUES N16
    throw std::runtime_error("crhmc presolve collapsed the cut body (dim " + std::to_string(ch->dim_int) + " < " +
                             std::to_string(g_crhmc_dim0 + 1) + "; body thinner than ipmDistanceTol, N16)");
  ch->burn(burn >= 0 ? burn : ch->default_burn());
  res.cost.steps += ch->steps * CSIMD;
  if (!ch->ok) throw std::runtime_error("crhmc burn-in: " + ch->msg);
  return ch;
}

// n values of z, step-major over the CSIMD chains (as advance_sampler), `thin` walk steps between recorded points
static std::vector<NT> crhmc_draw(CrhmcChains& ch, int n, Result& res, int thin = 1) {
  std::vector<NT> z;
  int steps = (n + CSIMD - 1) / CSIMD;
  for (int s = 0; s < steps; ++s) {
    for (int k = 0; k < thin; ++k) ch.step();
    for (int q = 0; q < CSIMD; ++q) z.push_back(ch.z(q));
  }
  res.cost.steps += (unsigned long long)steps * thin * CSIMD;
  if (!ch.ok) throw std::runtime_error("crhmc: " + ch.msg);
  return z;
}

static Result run_hybrid_crhmc(OrigProb const& P, double eps, int Np, int kp, double p0, double Rmax, long Lmax,
                               long burn, unsigned seed) {
  Result res;
  int d = P.A.cols();
  CRNG rng(d);
  rng.set_seed(seed);
  struct Level {
    NT t_body, t_next;
    std::unique_ptr<CrhmcChains> ch;
    double r_pilot;   // fraction of this level's pilot draws below t_next (target=pilot)
  };
  std::vector<Level> lev;
  int ns = std::max(1, int(std::lround(p0 * Np)));
  NT t_body = INF;
  auto ch = crhmc_body(P, INF, rng, res, burn);
  for (int level = 0; level < 2000; ++level) {
    std::vector<NT> z = crhmc_draw(*ch, Np, res, kp);
    NT t;
    if (schedule_step(z, ns, P.t0, t)) {   // as in the billiard pilot (since v3)
      long below = std::count_if(z.begin(), z.end(), [&](NT v) { return v <= P.t0; });
      lev.push_back({t_body, P.t0, std::move(ch), double(below) / Np});
      break;
    }
    lev.push_back({t_body, t, std::move(ch), double(std::count_if(z.begin(), z.end(), [&](NT v) { return v <= t; })) / Np});
    ch = crhmc_body(P, t, rng, res, burn);
    t_body = t;
    {
      char buf[160];
      std::snprintf(buf, sizeof buf, "hybrid-crhmc level %d t-c0=%.3e dim(prev body)=%d next dim=%d", level + 1,
                    double(t - P.t0), lev.back().ch->dim_int, ch->dim_int);
      stage(buf);
    }
  }
  int n = lev.size();
  double eps_i = eps / std::sqrt(double(n));
  double log_rho = 0;
  long total_L = 0;
  for (int i = 0; i < n; ++i) {
    CrhmcChains& C = *lev[i].ch;
    NT s = lev[i].t_next;
    std::vector<ChainStat> st(CSIMD);
    long block = 200;
    double r_hat = 0, ess = 0, rh = 0;
    while (true) {
      for (long u = 0; u < block; ++u) {
        C.step();
        for (int q = 0; q < CSIMD; ++q) {
          unsigned char h = C.z(q) <= s;
          st[q].ind.push_back(h);
          st[q].hits += h;
          ++st[q].L;
        }
      }
      res.cost.steps += (unsigned long long)block * CSIMD;
      if (!C.ok) throw std::runtime_error("crhmc: " + C.msg);
      long hits = 0, L = 0;
      for (auto const& c : st) { hits += c.hits; L += c.L; }
      r_hat = double(hits) / L;
      ess = ess_pooled(st, r_hat);
      rh = rhat(st);
      double r_t = (g_target_pilot && lev[i].r_pilot > 0) ? lev[i].r_pilot : r_hat;   // as in the billiard hybrid
      double need = (r_t > 0) ? (1 - r_t) / (r_t * eps_i * eps_i) : 1e300;
      // a level with no hit never stops early (rho > 0; returning 0 would give relative error 1 and log 0); at Lmax it
      // is reported unresolved. Constant chains that disagree have rhat() = 1e9 and continue; all-hit chains may stop.
      if ((ess >= need && rh < Rmax && hits > 0) || st[0].L >= Lmax) break;
      double grow = (ess > 0 && r_hat > 0) ? std::min(1.0, std::max(0.1, need / ess - 1.0)) : 1.0;
      block = std::max(200L, (long)std::ceil(grow * st[0].L));
    }
    if (st[0].L >= Lmax) ++res.cost.failures;
    total_L += st[0].L * CSIMD;
    stage("hybrid-crhmc level " + std::to_string(i) + " r=" + std::to_string(r_hat) + " L/chain=" +
          std::to_string(st[0].L) + " ess=" + std::to_string(ess) + " tau=" +
          std::to_string(st[0].L * CSIMD / std::max(ess, 1.0)) + " Rhat=" + std::to_string(rh) +
          " eta=" + std::to_string(C.eta()));
    if (r_hat <= 0) { log_rho = -INF; break; }
    log_rho += std::log(r_hat);
  }
  res.levels = n;
  res.extra = double(total_L);
  res.log_rho = log_rho;
  return res;
}

// the MATLAB repo's rules (see run_repo) with volesti CRHMC, CSIMD chains, W from the internal dimension
static Result run_repo_crhmc(OrigProb const& P, double eps, bool prefill, long burn, unsigned seed) {
  Result res;
  const int nu = 10, Nn = 320, NNU = nu * Nn, max_bisect = 100, max_anneal = 200;
  const double r = 0.1, delta = 0.05, tq = 0.8833933945;
  int d = P.A.cols();
  CRNG rng(d);
  rng.set_seed(seed);
  struct BodyRec {
    NT t;
    std::unique_ptr<CrhmcChains> ch;
  };
  std::vector<BodyRec> bodies;
  int failed_searches = 0;
  auto bsearch = [&](std::vector<NT> const& z, NT lo, NT hi, double& rinit) {
    rinit = std::numeric_limits<double>::quiet_NaN();
    double theta = 0;
    for (int i = 0; i < max_bisect; ++i) {
      if (hi - lo < 1e-8 * std::max(std::abs(hi), NT(1))) { rinit = theta; return 0.5 * (lo + hi); }
      NT tm = 0.5 * (lo + hi);
      TTest tt = ttests(z, tm, nu, r, delta, tq, &theta);
      if (tt.U && tt.L) { rinit = theta; return tm; }
      if (!tt.U) hi = tm; else lo = tm;
    }
    ++failed_searches;
    return 0.5 * (lo + hi);
  };
  std::vector<double> init_ratios;
  bodies.push_back({INF, crhmc_body(P, INF, rng, res, burn)});
  std::vector<NT> z = crhmc_draw(*bodies[0].ch, NNU, res);
  z.resize(NNU);
  NT t_max = *std::max_element(z.begin(), z.end());
  double theta;
  if (ttests(z, P.t0, nu, r, delta, tq, &theta).L) {
    init_ratios.push_back(theta);
  } else {
    double ri;
    NT tstar = bsearch(z, P.t0, t_max, ri);
    size_t cur = 0;
    if (tstar < t_max - 1e-8 * std::abs(t_max)) {
      bodies.push_back({tstar, crhmc_body(P, tstar, rng, res, burn)});
      cur = bodies.size() - 1;
    }
    if (!std::isnan(ri)) init_ratios.push_back(ri);
    NT t_curr = std::isfinite(bodies[cur].t) ? bodies[cur].t : t_max;
    bool lpass = false;
    for (int it = 0; it < max_anneal; ++it) {
      z = crhmc_draw(*bodies[cur].ch, NNU, res);
      z.resize(NNU);
      if (ttests(z, P.t0, nu, r, delta, tq, &theta).L) {
        init_ratios.push_back(theta);
        lpass = true;
        break;
      }
      NT tn = bsearch(z, P.t0, t_curr, ri);
      bodies.push_back({tn, crhmc_body(P, tn, rng, res, burn)});
      cur = bodies.size() - 1;
      if (!std::isnan(ri)) init_ratios.push_back(ri);
      t_curr = tn;
      stage("repo-crhmc body " + std::to_string(cur) + " t=" + std::to_string(tn));
    }
    if (!lpass) ++res.cost.failures;
  }
  int n = bodies.size();
  double eps_i = eps / std::sqrt(double(n + 1));
  double log_rho = 0;
  for (int i = 0; i < n; ++i) {
    CrhmcChains& C = *bodies[i].ch;
    long W = (long)std::ceil(CSIMD * std::pow(NT(C.dim_int), 0.52)) + 400;
    NT t_in = (i + 1 < n) ? bodies[i + 1].t : P.t0;
    double count = 0, total = 0;
    if (prefill && i < (int)init_ratios.size() && init_ratios[i] > 0 && init_ratios[i] < 1) {
      count = std::round(init_ratios[i] * NNU);
      total = NNU;
    }
    std::deque<std::pair<long, double>> qmin, qmax;
    long j = 0, cap = 50000000L;
    double rh = 0;
    bool done = false;
    while (!done) {
      C.step();
      res.cost.steps += CSIMD;
      if (!C.ok) throw std::runtime_error("crhmc: " + C.msg);
      for (int q = 0; q < CSIMD; ++q) {
        count += (C.z(q) <= t_in);
        total += 1;
        ++j;
        rh = count / total;
        while (!qmin.empty() && qmin.back().second >= rh) qmin.pop_back();
        while (!qmax.empty() && qmax.back().second <= rh) qmax.pop_back();
        qmin.emplace_back(j, rh);
        qmax.emplace_back(j, rh);
        while (qmin.front().first <= j - W) qmin.pop_front();
        while (qmax.front().first <= j - W) qmax.pop_front();
        if (j >= W) {
          double wmax = qmax.front().second, wmin = qmin.front().second;
          if (wmax > 0 && (wmax - wmin) / wmax <= eps_i / 2) { done = true; break; }
        }
        if (j >= cap) { ++res.cost.failures; done = true; break; }
      }
    }
    stage("repo-crhmc ratio " + std::to_string(i) + " r=" + std::to_string(rh) + " values=" + std::to_string(j));
    log_rho += std::log(std::max(rh, 1e-300));
  }
  res.levels = n;
  res.extra = failed_searches;
  res.log_rho = log_rho;
  return res;
}

// sampler check: CSIMD chains on P, L steps after burn-in; indicator c.x <= c0. log_rho = log(mean), extra = tau
// (chain steps per effective sample, batch means pooled), levels = internal dim
static Result run_crhmc_check(OrigProb const& P, long L, long burn, unsigned seed) {
  Result res;
  int d = P.A.cols();
  CRNG rng(d);
  rng.set_seed(seed);
  auto ch = crhmc_body(P, INF, rng, res, burn);
  std::vector<ChainStat> st(CSIMD);
  auto t0 = Clock::now();
  for (long s = 0; s < L; ++s) {
    ch->step();
    for (int q = 0; q < CSIMD; ++q) {
      unsigned char h = ch->z(q) <= P.t0;
      st[q].ind.push_back(h);
      st[q].hits += h;
      ++st[q].L;
    }
  }
  res.cost.steps += (unsigned long long)L * CSIMD;
  long hits = 0;
  for (auto const& c : st) hits += c.hits;
  double r_hat = double(hits) / (L * CSIMD), ess = 0;
  for (auto const& c : st) ess += ess_batch_means(c, r_hat);
  res.log_rho = std::log(r_hat);
  res.extra = L * CSIMD / std::max(ess, 1.0);
  res.levels = ch->dim_int;
  stage("crhmc check: warmup=" + std::to_string(ch->warmup_steps) + " r=" + std::to_string(r_hat) + " tau=" + std::to_string(res.extra) + " Rhat=" +
        std::to_string(rhat(st)) + " eta=" + std::to_string(ch->eta()) + " sec/step=" +
        std::to_string(seconds_since(t0) / L) + " accept=" + std::to_string(ch->walk->average_acceptance_prob));
  return res;
}

// --- vdirect: plain Monte Carlo with a volesti walk (independent implementation), on the rounded polytope ---
template <typename WalkPolicy>
static Result run_vdirect(Rounded const& R, long N, int k, int burn, unsigned seed) {
  Result res;
  int d = R.A.cols();
  Hpoly P(d, R.A, R.b);
  BoostRandomNumberGenerator<boost::mt19937, NT> vrng(d);
  vrng.set_seed(seed);
  Point p(d);   // origin = ellipsoid centre of the rounded polytope
  typename WalkPolicy::template Walk<Hpoly, BoostRandomNumberGenerator<boost::mt19937, NT>> walk(P, p, vrng);
  for (int i = 0; i < burn; ++i) walk.apply(P, p, 1, vrng);
  long below = 0;
  for (long i = 0; i < N; ++i) {
    walk.apply(P, p, k, vrng);
    below += (R.c.dot(p.getCoefficients()) <= R.t0);
  }
  res.cost.steps = (unsigned long long)N * k + burn;
  res.levels = 1;
  res.extra = below;
  res.log_rho = std::log(double(below) / N);
  return res;
}

// --- naive: two volesti volumes ---

using VRNG = BoostRandomNumberGenerator<boost::mt19937, NT>;

static std::string g_walk = "abw";
static bool g_round = true;
static bool g_logdet = false;
static unsigned g_wlen = 1;     // naive: volesti walk_length (wlen=; volesti default 1)

static double log_volume(MT const& A, VT const& b, double eps, unsigned seed) {
  Hpoly P(A.cols(), A, b);
  auto ib = P.ComputeInnerBall();
  if (ib.second < 0) return std::numeric_limits<double>::quiet_NaN();
  double lrv = 0;
  if (g_round) {
    auto rnd = inscribed_ellipsoid_rounding<MT, VT, NT>(P, ib.first);
    // log|det T| from the returned T, not log(round_val): round_val is a product of determinants and loses
    // precision / underflows on small bodies (volesti W6 defect (d)); identical where round_val is accurate
    // log|det T| as a sum of logs of the LU pivots: the determinant itself overflows in high dimension (RECON1 y-form,
    // d = 931: both round_val and det(T) are inf in double)
    NT logdet = std::get<0>(rnd).partialPivLu().matrixLU().diagonal().cwiseAbs().array().log().sum();
    lrv = g_logdet ? logdet : std::log(std::get<2>(rnd));
    stage("rounding: log round_val = " + std::to_string(std::log(std::get<2>(rnd))) + ", log|det T| = " +
          std::to_string(logdet));
  }
  VRNG rng(A.cols());
  rng.set_seed(seed);
  std::pair<double, double> v;
  if (g_walk == "abw") v = volume_cooling_balls<AcceleratedBilliardWalk>(P, rng, eps, g_wlen);
  else if (g_walk == "bw") v = volume_cooling_balls<BilliardWalk>(P, rng, eps, g_wlen);
  else if (g_walk == "cdhr") v = volume_cooling_balls<CDHRWalk>(P, rng, eps, g_wlen);
  else if (g_walk == "cg_cdhr" || g_walk == "cg_ball") {
    // Gaussian cooling (Cousins-Vempala); returns the volume in linear space (VOLESTI_ISSUES N1: may overflow)
    double vol = g_walk == "cg_cdhr" ? volume_cooling_gaussians<GaussianCDHRWalk>(P, rng, eps, g_wlen)
                                     : volume_cooling_gaussians<GaussianBallWalk>(P, rng, eps, g_wlen);
    if (!(vol > 0) || !std::isfinite(vol)) return std::numeric_limits<double>::quiet_NaN();
    return std::log(vol) + lrv;
  }
  else throw std::runtime_error("walk");
  if (v.second <= 0 && !(v.first > -1e300)) return std::numeric_limits<double>::quiet_NaN();
  return v.first + lrv;
}

// ---------------------------------------------------------------------------------------------------------------

// `relvol selftest`: both branches of the schedule-pass decision on the projections (0.1, 0.2, 0.7, 0.9) with ns = 1
static int selftest() {
  std::vector<NT> z = {0.7, 0.1, 0.9, 0.2};
  NT t;
  bool stop1 = schedule_step(z, 1, 0.25, t);
  bool ok1 = stop1 && t == NT(0.25);   // two points <= 0.25: stop at c0
  NT t2;
  bool stop2 = schedule_step(z, 1, 0.15, t2);
  bool ok2 = !stop2 && t2 == NT(0.2);   // one point <= 0.15: continue at u = 0.2
  std::cout << "schedule step, c0=0.25: " << (stop1 ? "stop" : "continue") << " t=" << t << (ok1 ? " ok" : " FAIL")
            << "\nschedule step, c0=0.15: " << (stop2 ? "stop" : "continue") << " t=" << t2 << (ok2 ? " ok" : " FAIL")
            << "\n";
  return ok1 && ok2 ? 0 : 1;
}

int main(int argc, char** argv) {
  if (argc == 2 && std::string(argv[1]) == "selftest") return selftest();
  if (argc < 3) {
    std::cerr << "usage: relvol <case> <split|note|hybrid|repo|naive|direct> [key=value ...]\n";
    return 2;
  }
  std::string file = argv[1], method = argv[2];
  std::map<std::string, std::string> kv;
  for (int i = 3; i < argc; ++i) {
    std::string a = argv[i];
    auto p = a.find('=');
    if (p != std::string::npos) kv[a.substr(0, p)] = a.substr(p + 1);
  }
  auto get = [&](std::string const& key, std::string const& def) { return kv.count(key) ? kv[key] : def; };
  unsigned seed = std::stoul(get("seed", "1"));
  int N = std::stoi(get("N", "1000"));
  double p0 = std::stod(get("p0", "0.1"));
  int k = std::stoi(get("k", "1"));
  int burn = std::stoi(get("burn", "100"));
  double eps = std::stod(get("eps", "0.1"));
  std::string Wspec = get("W", "note");
  double Wcap = std::stod(get("Wcap", "100"));

  auto t_read = Clock::now();   // input reading is outside time_s; readtime=1 reports it on stderr
  Case cs;
  OrigProb sfP;
  bool is_sf = file.size() > 7 && file.substr(file.size() - 7) == ".sfcase";
  if (is_sf) {   // sf path / fva path / reaction index / c0: P = {S v = 0, lb <= v <= ub}, cut v_r <= c0
    std::ifstream in(file);
    std::string sfp, fvap;
    int r;
    std::string c0s;
    in >> sfp >> fvap >> r >> c0s;
    if (!sfp.empty() && sfp[0] != '/') {   // relative to the .sfcase file's directory
      auto slash = file.find_last_of('/');
      if (slash != std::string::npos) sfp = file.substr(0, slash + 1) + sfp;
    }
    std::ifstream sf(sfp);
    int mm = 0, nn = 0, nnz = 0;
    if (!in || !(sf >> mm >> nn >> nnz) || r < 0 || r >= nn) {
      std::cerr << "cannot read " << file << " (model " << sfp << ", reaction " << r << ")\n";
      return 2;
    }
    std::vector<Eigen::Triplet<NT>> trip;
    for (int k2 = 0; k2 < nnz; ++k2) { int i, j; NT v; sf >> i >> j >> v; trip.emplace_back(i - 1, j - 1, v); }
    sfP.Aeq.resize(mm, nn);
    sfP.Aeq.setFromTriplets(trip.begin(), trip.end());
    sfP.beq = VT::Zero(mm);
    sfP.lb.resize(nn);
    sfP.ub.resize(nn);
    for (int j = 0; j < nn; ++j) sf >> sfP.lb(j) >> sfP.ub(j);
    bool bad_index = false;
    for (auto const& t : trip) bad_index |= t.row() < 0 || t.row() >= mm || t.col() < 0 || t.col() >= nn;
    if (!sf || bad_index) {   // a token that is not a number stops the stream; without this check the rest read as 0
      std::cerr << "malformed model " << sfp << " (expected m n nnz, nnz triplets, n bound pairs)\n";
      return 2;
    }
    sfP.A = MT(0, nn);
    sfP.b = VT(0);
    sfP.c = VT::Zero(nn);
    sfP.c(r) = 1;
    sfP.t0 = std::stod(c0s);
    cs.d = nn;
    cs.m = mm;
    cs.c0spec = c0s;
  } else if (!read_case(file, cs)) {
    std::cerr << "cannot read " << file << "\n";
    return 2;
  }
  if (get("readtime", "0") == "1")
    std::cerr << "read input: " << seconds_since(t_read) << " s (d=" << cs.d << ", m=" << cs.m << ")" << std::endl;
  if (get("readonly", "0") == "1") return 0;   // with readtime=1: time the reading alone, run nothing
  std::string name = file.substr(file.find_last_of('/') + 1);
  auto t_start = Clock::now();
  g_t0 = t_start;
  g_verbose = get("verbose", "0") == "1";
  g_walk = get("walk", "abw");
  g_round = get("round", "1") == "1";
  g_logdet = get("logdet", "0") == "1";
  g_dimcheck = get("dimcheck", "0") == "1";
  g_wlen = std::stoul(get("wlen", "1"));

  // CRHMC methods run on the original polytope: no rounding, no LPs (exact cases have a numeric c0)
  if (get("sampler", "billiard") == "crhmc" || method == "crhmccheck") {
    if (cs.c0spec.rfind("frac:", 0) == 0) {
      std::cerr << "crhmc methods need a numeric c0\n";
      return 2;
    }
    OrigProb OP = is_sf ? sfP : OrigProb{cs.A, cs.b, cs.c, VT(), VT(), std::stod(cs.c0spec), CSpMat(), VT()};
    if (!is_sf && get("box", "0") == "1") {   // redundant bounding box, as given to PSM in e12 (cases_box/<case>.box)
      std::string bf = file.substr(0, file.find_last_of('/')) + "_box/" + name.substr(0, name.size() - 4) + ".box";
      std::ifstream in(bf);
      if (!in) { std::cerr << "cannot read " << bf << "\n"; return 2; }
      OP.lb.resize(cs.d);
      OP.ub.resize(cs.d);
      for (int j = 0; j < cs.d; ++j) in >> OP.lb(j) >> OP.ub(j);
      VT w = OP.ub - OP.lb;
      OP.lb -= 1e-6 * w;
      OP.ub += 1e-6 * w;
    }
    long burn_c = std::stol(get("cburn", "-1"));
    g_crhmc_weight = get("cweight", "1") == "1";
    g_crhmc_reg = get("creg", "1") == "1";
    g_crhmc_thresh = std::stod(get("cthresh", "-1"));
    unsigned seed_c = seed;
    Result res;
    std::ostringstream ps;
    try {
      if (method == "hybrid") {
        int Np = std::stoi(get("Np", "500")), kp = std::stoi(get("kp", "10"));
        double Rmax = std::stod(get("Rmax", "1.05"));
        long Lmax = std::stol(get("Lmax", "25000000"));
        if (burn_c < 0) burn_c = std::stol(get("hburn", "5000"));   // steps after the warm-up; 5000: 500 left a -5% bias on deep cuts at d = 10 (e13e)
        g_target_pilot = get("target", "pilot") == "pilot";
        ps << "eps=" << eps << ";Np=" << Np << ";kp=" << kp << ";sampler=crhmc;box=" << get("box", "0")
           << (g_target_pilot ? ";target=pilot" : "");
        res = run_hybrid_crhmc(OP, eps, Np, kp, p0, Rmax, Lmax, burn_c, seed_c);
      } else if (method == "repo") {
        bool pre = get("prefill", "1") == "1";
        ps << "eps=" << eps << ";prefill=" << pre << ";sampler=crhmc;box=" << get("box", "0");
        res = run_repo_crhmc(OP, eps, pre, burn_c, seed_c);
      } else if (method == "crhmccheck") {
        long L = std::stol(get("L", "20000"));
        ps << "L=" << L << ";box=" << get("box", "0") << ";cweight=" << g_crhmc_weight << ";creg=" << g_crhmc_reg << ";cthresh=" << g_crhmc_thresh;
        res = run_crhmc_check(OP, L, burn_c, seed_c);
      } else {
        std::cerr << "method " << method << " has no crhmc version\n";
        return 2;
      }
    } catch (std::exception const& e) {
      std::cerr << "crhmc failed: " << e.what() << "\n";
      return 4;
    }
    std::cout.precision(10);
    std::cout << name << "," << method << "," << ps.str() << "," << seed << "," << cs.d << "," << cs.m << ","
              << res.log_rho << "," << res.levels << "," << seconds_since(t_start) << "," << res.cost.steps << ","
              << res.cost.reflections << "," << res.extra << "," << res.cost.failures << "," << cs.log_rho_exact
              << "\n";
    return 0;
  }

  // threshold
  // volesti max-inscribed-ellipsoid rounding, x = T y + shift; shared by the sampling methods, and the LPs for
  // t_lo / t_hi are solved on the rounded polytope (lp_solve stalls on the ill-conditioned originals).
  // ellround=0 skips the rounding (the origin must be strictly interior; use preround=R with hybrid instead), and
  // lp=0 skips the two LPs (c0 must be numeric and strictly between t_lo and t_hi): for large metabolic models, whose
  // case files carry a precomputed c0 (experiments/generators/make_metabolic.py).
  bool ellround = get("ellround", "1") == "1", use_lp = get("lp", "1") == "1";
  // naive rounds each of its two bodies itself (log_volume), so with a numeric c0 it needs neither this rounding nor
  // the LPs; skipping them keeps its wall time to the two volume computations (since 2026-11-14; earlier naive
  // times include this setup, minutes at d = 1000)
  bool naive_bare = method == "naive" && cs.c0spec.rfind("frac:", 0) != 0;
  if (naive_bare) ellround = use_lp = false;
  Rounded R;
  NT cshift = 0;
  if (ellround) {
    Hpoly P(cs.d, cs.A, cs.b);
    auto ib = P.ComputeInnerBall();
    stage("inner ball r=" + std::to_string(ib.second));
    if (ib.second < 0) {
      std::cerr << "no inner ball\n";
      return 3;
    }
    auto rnd = inscribed_ellipsoid_rounding<MT, VT, NT>(P, ib.first);
    stage("rounded");
    R.A = P.get_mat();
    R.b = P.get_vec();
    R.c = std::get<0>(rnd).transpose() * cs.c;
    cshift = cs.c.dot(std::get<1>(rnd));
  } else {
    if (!naive_bare && !(cs.b.minCoeff() > 0)) {
      std::cerr << "ellround=0 needs the origin strictly inside (b > 0)\n";
      return 3;
    }
    R.A = cs.A;
    R.b = cs.b;
    R.c = cs.c;
  }
  double t_lo = -std::numeric_limits<double>::infinity(), t_hi = std::numeric_limits<double>::infinity();
  if (use_lp) {
    t_lo = lp_opt(R.A, R.b, R.c, false) + cshift;
    t_hi = lp_opt(R.A, R.b, R.c, true) + cshift;
    stage("LP done t_lo=" + std::to_string(t_lo) + " t_hi=" + std::to_string(t_hi));
  } else if (cs.c0spec.rfind("frac:", 0) == 0) {
    std::cerr << "lp=0 needs a numeric c0\n";
    return 2;
  }
  double c0;
  if (cs.c0spec.rfind("frac:", 0) == 0)
    c0 = t_lo + std::stod(cs.c0spec.substr(5)) * (t_hi - t_lo);
  else
    c0 = std::stod(cs.c0spec);
  R.t0 = c0 - cshift;

  Result res;
  std::string params;
  if (!(t_lo <= t_hi)) {
    std::cerr << "LP failed\n";
    return 3;
  }
  if (c0 >= t_hi) {
    res.log_rho = 0;
    params = "trivial";
  } else if (c0 <= t_lo) {
    res.log_rho = -std::numeric_limits<double>::infinity();
    params = "empty";
  } else if (method == "naive") {
    // two independent volesti volumes on the original bodies (each rounded inside log_volume)
    std::ostringstream ps;
    ps << "eps=" << eps << ";walk=" << g_walk << ";round=" << g_round << (g_wlen != 1 ? ";wlen=" + std::to_string(g_wlen) : "")
       << (g_logdet ? ";logdet=1" : "");
    params = ps.str();
    MT A2(cs.m + 1, cs.d);
    VT b2(cs.m + 1);
    A2 << cs.A, cs.c.transpose();
    b2 << cs.b, c0;
    // the two volumes in turn, with a stage line between them: vol(P) can be amortised over many cuts, so its
    // time is reported separately (stderr with verbose=1; the CSV time is the total)
    double lv1 = log_volume(cs.A, cs.b, eps, seed);
    stage("vol(P) done: log vol(P) = " + std::to_string(lv1));
    double lv2 = log_volume(A2, b2, eps, seed + 7919);
    res.log_rho = lv2 - lv1;
    res.levels = 2;
    res.extra = lv1;   // log vol(P), to check against known volumes
    stage("log vol(P) = " + std::to_string(lv1) + ", log vol(P cap H) = " + std::to_string(lv2));
  } else {
    std::mt19937_64 rng(seed);
    std::ostringstream ps;
    if (method == "split") {
      ps << "N=" << N << ";p0=" << p0 << ";k=" << k;
      res = run_split(R, N, p0, k, burn, rng);
    } else if (method == "vdirect") {
      std::string w = get("vwalk", "rdhr");
      ps << "N=" << N << ";k=" << k << ";vwalk=" << w;
      if (w == "rdhr") res = run_vdirect<RDHRWalk>(R, N, k, burn, seed);
      else if (w == "cdhr") res = run_vdirect<CDHRWalk>(R, N, k, burn, seed);
      else if (w == "bw") res = run_vdirect<BilliardWalk>(R, N, k, burn, seed);
      else { std::cerr << "vwalk\n"; return 2; }
    } else if (method == "direct") {
      ps << "N=" << N << ";k=" << k;
      res = run_direct(R, N, k, burn, rng);
    } else if (method == "hybrid") {
      int Np = std::stoi(get("Np", "500")), kp = std::stoi(get("kp", "3")), nch = std::stoi(get("chains", "4"));
      double Rmax = std::stod(get("Rmax", "1.05"));
      long Lmax = std::stol(get("Lmax", "100000000"));
      g_target_pilot = get("target", "pilot") == "pilot";
      g_preround = std::stoi(get("preround", "0"));
      g_start_fresh = get("start", "pilot") == "fresh";
      g_fburn = std::stol(get("fburn", "0"));
      g_tau0 = std::stod(get("tau0", "0"));
      g_Lfix = std::stol(get("Lfix", "0"));
      g_taufile = get("taufile", "");
      // p0 is recorded when it is not the default (since 2026-11-14; the v2 p0 sweep rows lack it)
      ps << "eps=" << eps << ";Np=" << Np << ";kp=" << kp << ";chains=" << nch << (g_target_pilot ? ";target=pilot" : "")
         << (get("p0", "") != "" && p0 != 0.1 ? ";p0=" + get("p0", "") : "")
         << (g_preround ? ";preround=" + std::to_string(g_preround) : "") << (ellround ? "" : ";ellround=0")
         << (use_lp ? "" : ";lp=0") << (g_start_fresh ? ";start=fresh;fburn=" + std::to_string(g_fburn) : "")
         << (g_tau0 > 0 ? ";tau0=" + get("tau0", "") : "") << (g_Lfix > 0 ? ";Lfix=" + std::to_string(g_Lfix) : "");
      res = run_hybrid(R, eps, Np, kp, p0, nch, Rmax, Lmax, burn, rng);
    } else if (method == "repo") {
      int nch = std::stoi(get("chains", "8"));
      bool pre = get("prefill", "1") == "1";
      long Wr = std::stol(get("Wrepo", "0"));
      double dimfac = std::stod(get("dimfac", "1"));
      ps << "eps=" << eps << ";chains=" << nch << ";prefill=" << pre << ";Wrepo=" << Wr << ";dimfac=" << dimfac;
      res = run_repo(R, eps, nch, pre, Wr, dimfac, rng);
    } else if (method == "note") {
      long W = (Wspec == "note") ? 4L * cs.d * cs.d + 500 : std::stol(Wspec);
      ps << "eps=" << eps << ";W=" << W << ";k=" << k;
      res = run_note(R, eps, W, Wcap, k, burn, rng);
    } else {
      std::cerr << "unknown method " << method << "\n";
      return 2;
    }
    params = ps.str();
  }
  double secs = seconds_since(t_start);
  std::cout.precision(10);
  std::cout << name << "," << method << "," << params << "," << seed << "," << cs.d << "," << cs.m << ","
            << res.log_rho << "," << res.levels << "," << secs << "," << res.cost.steps << ","
            << res.cost.reflections << "," << res.extra << "," << res.cost.failures << ","
            << cs.log_rho_exact << "\n";
  return 0;
}
