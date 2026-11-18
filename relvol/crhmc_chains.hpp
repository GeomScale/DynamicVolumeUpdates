// CRHMC chains from volesti (include/random_walks/crhmc, include/preprocess/crhmc) for relvol.cpp.
//
// One CrhmcChains object = one presolved body {A x <= b, c.x <= t, lb <= x <= ub} in ORIGINAL coordinates and one
// volesti CRHMC walk with CSIMD chains (simdLen), as PolytopeSamplerMatlab's Sampler with simdLen chains. Uniform
// target (zero potential). Chains start at the presolve centre; burn() runs the walk with its adaptive modules
// (step size, weight, regulariser) and then freezes them all (disable_adaptive, the equivalent of PSM's
// `s.freezed = true`), so the chain used for estimation is time-homogeneous.
#pragma once

#include <memory>
#include <string>

#include "ode_solvers/ode_solvers.hpp"
#include "preprocess/crhmc/crhmc_input.h"
#include "preprocess/crhmc/crhmc_problem.h"

constexpr int CSIMD = 4;
// bisection switches for B27 (set from relvol key=value: cweight, creg)
inline bool g_crhmc_weight = true, g_crhmc_reg = true;
inline double g_crhmc_thresh = -1;   // solver_accuracy_threshold override (<0: default 1e-2)   // PSM's prebuilt default (simdLen = 4 without a C++ compiler for MATLAB)

using CSpMat = Eigen::SparseMatrix<NT>;
using CFunc = ZeroScalarFunctor<Point>;
using CGrad = ZeroFunctor<Point>;
using CInput = crhmc_input<CSpMat, Point, CFunc, CGrad, CGrad>;
using CProblem = crhmc_problem<Point, CInput>;
using CRNG = BoostRandomNumberGenerator<boost::mt19937, NT>;
using CSolver = ImplicitMidpointODESolver<Point, NT, CProblem, CGrad, CSIMD>;
using CWalk = CRHMCWalk::Walk<Point, CProblem, CRNG, CGrad, CFunc, CSolver>;
using CParams = CRHMCWalk::parameters<NT, CGrad>;

struct CrhmcChains {
  std::unique_ptr<CInput> input;
  std::unique_ptr<CProblem> problem;
  std::unique_ptr<CParams> params;
  std::unique_ptr<CWalk> walk;
  CRNG* rng;
  VT c;                       // statistic z = c.x (original coordinates)
  MT X;                       // current points, d x CSIMD, original coordinates
  int dim_int = 0;            // internal (presolved, slack) dimension, as PSM's size(sampler.x, 2)
  int eq_int = 0;             // equality rows left after presolve (geometric dimension = dim_int - their rank)
  unsigned long long steps = 0;   // walk applications (each advances all CSIMD chains)
  bool ok = true;
  std::string msg;

  // A x <= b, plus c.x <= t if t is finite; lb/ub empty = volesti's default (+-1e7)
  CrhmcChains(MT const& A, VT const& b, VT const& lb, VT const& ub, VT const& c_, NT t, CRNG& r,
              CSpMat const* Aeq = nullptr, VT const* beq = nullptr)
      : rng(&r), c(c_) {
    int d = A.cols(), m0 = A.rows(), m = m0 + (std::isfinite(t) ? 1 : 0);
    input.reset(new CInput(d));
    MT Ai(m, d);
    VT bi(m);
    Ai.topRows(m0) = A;
    bi.head(m0) = b;
    if (m > m0) {
      Ai.row(m0) = c.transpose();
      bi(m0) = t;
    }
    input->Aineq = Ai.sparseView();
    input->bineq = bi;
    if (Aeq) {
      input->Aeq = *Aeq;
      input->beq = *beq;
    }
    if (lb.size() == d) {
      input->lb = lb;
      input->ub = ub;
    }
    problem.reset(new CProblem(*input));
    if (problem->terminate) {
      ok = false;
      msg = problem->terminate_message;
      return;
    }
    Point p(problem->center);
    problem->options.simdLen = CSIMD;
    problem->options.DynamicWeight = g_crhmc_weight;
    problem->options.DynamicRegularizer = g_crhmc_reg;
    if (g_crhmc_thresh > 0) problem->options.solver_accuracy_threshold = g_crhmc_thresh;
    params.reset(new CParams(input->df, p.dimension(), problem->options));
    if (input->df.params.eta > 0) params->eta = input->df.params.eta;
    walk.reset(new CWalk(*problem, p, input->df, input->f, *params));
    dim_int = problem->dimension();
    eq_int = problem->equations();
    X = walk->getPoints();
  }

  void step() {
    walk->apply(*rng, 1);
    ++steps;
    if (problem->terminate) {
      ok = false;
      msg = problem->terminate_message;
    }
    X = walk->getPoints();
  }
  NT z(int q) const { return c.dot(X.col(q)); }
  // Burn-in: run with all adaptive modules until the step-size warm-up has finished (the step size starts at 1e-3
  // and ramps to initialStep = 0.2 over warmUpStep = 10 effective steps; this takes hundreds of steps), then nsteps
  // more steps so that the step size can shrink to its acceptance target, then freeze everything.
  // Note: volesti's disable_adaptive() stops the warm-up too, whereas PSM's `s.freezed = true` blocks only the
  // shrinking (the warm-up branch of DynamicStepSize.step runs before the freezed check). Freezing before the warm-up
  // has finished therefore leaves volesti at a tiny step size, and PSM at 0.2 with no further shrinking.
  long warmup_steps = -1;
  void burn(long nsteps, long cap = 200000) {
    auto& tuner = walk->module_update->tune_step_size;
    while (ok && tuner && !tuner->warmupFinished && (long)steps < cap) step();
    warmup_steps = (long)steps;
    for (long s = 0; s < nsteps && ok; ++s) step();
    walk->disable_adaptive();
  }
  long default_burn() const { return (long)std::ceil(15 * std::pow(NT(dim_int), 0.52)); }
  NT eta() const { return walk->get_current_eta(); }
};
