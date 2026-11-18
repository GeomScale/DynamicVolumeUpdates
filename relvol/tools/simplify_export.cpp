// Full-dimensional form of a metabolic model with volesti PR #520 (constrained-polytope simplification), for relvol.
//
// Input: a .sf model, P = {x : S x = 0, lb <= x <= ub} (|bound| >= 1e299 means none). simplify() presolves pinned
// variables, fixes degenerate dimensions by LP, drops dependent rows and removes redundant inequalities (Clarkson);
// transform() returns the full-dimensional polytope {z : A z <= b} with x = N z + shift. The polytope is P itself
// (no bound is tightened), so relative volumes of cuts are the same in both forms.
//
// Output (prefix OUT):
//   OUT.poly       relvol polytope: "d m", then A (m rows of d numbers), then b (m numbers)
//   OUT.N.npy      N, n x d float64 (row j: reaction j as a linear function of z, v_j = N_j z + shift_j)
//   OUT.shift.npy  shift, n float64
//   OUT.z0.npy     the simplifier's strictly interior point, in z (least-squares preimage), d float64
//   OUT.info       one CSV line: model,status,n,m,d,facets,t_simplify,t_transform,lps,pinned,fixed,removed_rows,
//                  interior_slack,max_SN,max_Sshift,max_Az_minus_b_at_interior
// Usage: simplify_export <model.sf> <OUT>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "Eigen/Eigen"
#include "cartesian_geom/cartesian_kernel.h"
#include "preprocess/constrained_polytope/simplifier.hpp"
#include "preprocess/constrained_polytope/transformation.hpp"

using NT = double;
using Kernel = Cartesian<NT>;
using Point = typename Kernel::Point;
using Polytope = ConstrainedPolytope<Point>;
using VT = Eigen::VectorXd;
using MT = Eigen::MatrixXd;
using SpMat = Eigen::SparseMatrix<NT>;
using Clock = std::chrono::steady_clock;

static bool read_sf(std::string const& file, SpMat& S, VT& lb, VT& ub) {
  std::ifstream in(file);
  if (!in) return false;
  int m, n, nnz;
  if (!(in >> m >> n >> nnz)) return false;
  std::vector<Eigen::Triplet<NT>> trip;
  trip.reserve(nnz);
  for (int k = 0; k < nnz; k++) {
    int i, j;
    NT v;
    in >> i >> j >> v;
    trip.emplace_back(i - 1, j - 1, v);
  }
  S.resize(m, n);
  S.setFromTriplets(trip.begin(), trip.end());
  lb.resize(n);
  ub.resize(n);
  for (int j = 0; j < n; j++) in >> lb(j) >> ub(j);
  return bool(in);
}

// numpy .npy (version 1.0), little-endian float64, C order
static void write_npy(std::string const& file, double const* data, std::vector<long> const& shape) {
  std::string sh = "(";
  for (size_t i = 0; i < shape.size(); ++i) sh += std::to_string(shape[i]) + (shape.size() == 1 ? "," : (i + 1 < shape.size() ? ", " : ""));
  sh += ")";
  std::string hdr = "{'descr': '<f8', 'fortran_order': False, 'shape': " + sh + ", }";
  size_t total = 10 + hdr.size() + 1;
  hdr += std::string((64 - total % 64) % 64, ' ') + "\n";
  std::ofstream out(file, std::ios::binary);
  out.write("\x93NUMPY\x01\x00", 8);
  uint16_t len = hdr.size();
  out.write(reinterpret_cast<char const*>(&len), 2);
  out << hdr;
  long cnt = 1;
  for (long s : shape) cnt *= s;
  out.write(reinterpret_cast<char const*>(data), cnt * sizeof(double));
}

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "usage: simplify_export <model.sf> <OUT>\n";
    return 1;
  }
  std::string file = argv[1], out = argv[2];
  std::string model = file.substr(file.find_last_of('/') + 1);
  model = model.substr(0, model.find_last_of('.'));
  SpMat S;
  VT lb, ub;
  if (!read_sf(file, S, lb, ub)) {
    std::cerr << "cannot read " << file << "\n";
    return 1;
  }
  int m = S.rows(), n = S.cols();
  NT const inf = std::numeric_limits<NT>::infinity();
  for (int j = 0; j < n; j++) {
    if (lb(j) <= -1e299) lb(j) = -inf;
    if (ub(j) >= 1e299) ub(j) = inf;
  }
  Polytope::MT Aeq = S, Ain(0, n);
  Polytope P(n, Aeq, VT::Zero(m), Ain, VT::Zero(0), lb, ub);

  auto t0 = Clock::now();
  SimplifierConfig config;
  auto res = simplify(P, config);
  double t_simplify = std::chrono::duration<double>(Clock::now() - t0).count();
  std::cerr << model << ": " << status_to_string(res.status) << ", pinned " << res.presolve.pinned_vars << ", fixed "
            << res.reduce.fixed_vars << ", removed rows " << res.dependent_rows.removed_rows << ", interior slack "
            << res.interior_point.slack << ", LPs " << res.solved_lps << ", " << t_simplify << " s\n";
  std::ofstream info(out + ".info");
  if (res.status != SimplifierStatus::OK) {
    info << model << "," << status_to_string(res.status) << "," << n << "," << m << ",,," << t_simplify << ",,"
         << res.solved_lps << "\n";
    return 2;
  }
  t0 = Clock::now();
  auto [HP, shift, N] = transform(res.polytope);
  double t_transform = std::chrono::duration<double>(Clock::now() - t0).count();
  MT A = HP.get_mat();
  VT b = HP.get_vec();
  int d = A.cols(), f = A.rows();

  // checks against the original model: S N, S shift, and that z = 0 ... is not assumed; use the min slack at the
  // point z* = least-squares preimage of the interior point
  double max_SN = d ? (S * N).cwiseAbs().maxCoeff() : 0.0;
  double max_Sshift = (S * shift).cwiseAbs().maxCoeff();
  double viol = std::numeric_limits<double>::quiet_NaN();
  VT z0 = VT::Zero(d);
  if (res.interior_point.point.size() == n && d) {
    z0 = N.colPivHouseholderQr().solve(res.interior_point.point - shift);
    viol = (A * z0 - b).maxCoeff();
  }
  std::cerr << model << ": d " << d << ", facets " << f << ", transform " << t_transform << " s, |SN| " << max_SN
            << ", |S shift| " << max_Sshift << ", max(Az-b) at interior point " << viol << "\n";

  FILE* pf = std::fopen((out + ".poly").c_str(), "w");
  std::fprintf(pf, "# %s: full-dimensional form by volesti PR #520 simplify() + transform(); x = N z + shift\n",
               model.c_str());
  std::fprintf(pf, "%d %d\n", d, f);
  for (int i = 0; i < f; ++i) {
    for (int j = 0; j < d; ++j) std::fprintf(pf, j ? " %.17g" : "%.17g", A(i, j));
    std::fprintf(pf, "\n");
  }
  for (int i = 0; i < f; ++i) std::fprintf(pf, i ? " %.17g" : "%.17g", b(i));
  std::fprintf(pf, "\n");
  std::fclose(pf);
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> Nr = N;
  write_npy(out + ".N.npy", Nr.data(), {(long)n, (long)d});
  write_npy(out + ".shift.npy", shift.data(), {(long)n});
  if (viol < 0) write_npy(out + ".z0.npy", z0.data(), {(long)d});
  info << model << ",OK," << n << "," << m << "," << d << "," << f << "," << t_simplify << "," << t_transform << ","
       << res.solved_lps << "," << res.presolve.pinned_vars << "," << res.reduce.fixed_vars << ","
       << res.dependent_rows.removed_rows << "," << res.interior_point.slack << "," << max_SN << "," << max_Sshift
       << "," << viol << "\n";
  return 0;
}
