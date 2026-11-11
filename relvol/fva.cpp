// Flux variability analysis with lp_solve: min and max of each v_j over {S v = 0, lb <= v <= ub}.
// Usage: fva <model.sf>  -> one line per reaction: j min max (0-based j)
#include <cstdio>
#include <fstream>
#include <iostream>
#include <vector>
#include "lp_lib.h"
int main(int argc, char** argv) {
  std::ifstream in(argv[1]);
  int m, n, nnz;
  in >> m >> n >> nnz;
  std::vector<std::vector<std::pair<int, double>>> rows(m);
  for (int k = 0; k < nnz; ++k) { int i, j; double v; in >> i >> j >> v; rows[i - 1].push_back({j, v}); }
  std::vector<double> lb(n), ub(n);
  for (int j = 0; j < n; ++j) in >> lb[j] >> ub[j];
  lprec* lp = make_lp(0, n);
  set_verbose(lp, 1);
  set_add_rowmode(lp, TRUE);
  for (auto const& r : rows) {
    std::vector<double> val; std::vector<int> col;
    for (auto const& e : r) { col.push_back(e.first); val.push_back(e.second); }
    add_constraintex(lp, val.size(), val.data(), col.data(), EQ, 0.0);
  }
  set_add_rowmode(lp, FALSE);
  for (int j = 0; j < n; ++j) set_bounds(lp, j + 1, lb[j], ub[j]);
  for (int j = 0; j < n; ++j) {
    double res[2];
    for (int s = 0; s < 2; ++s) {
      double one = 1.0; int col = j + 1;
      std::vector<double> zero(n + 1, 0.0);
      set_obj_fn(lp, zero.data());
      set_obj_fnex(lp, 1, &one, &col);
      if (s == 0) set_minim(lp); else set_maxim(lp);
      int ret = solve(lp);
      if (ret != OPTIMAL) { std::cerr << "LP failed j=" << j << " ret=" << ret << "\n"; return 1; }
      res[s] = get_objective(lp);
    }
    std::printf("%d %.12g %.12g\n", j, res[0], res[1]);
  }
  delete_lp(lp);
}
