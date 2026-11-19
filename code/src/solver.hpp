// Exact methods for APSP interdiction on top of Gurobi:
//   compact   single-level MILP of the paper
//   covering  covering decomposition of Israeli & Wood (master with SVIs only)
// Supervalid inequalities can be added to the compact formulation and are
// always active for the covering formulation.
#pragma once

#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "big_m.hpp"
#include "instance.hpp"
#include "shortest_paths.hpp"

class GRBEnv;

namespace apsp {

inline constexpr double NaN = std::numeric_limits<double>::quiet_NaN();

struct Config {
    std::string model = "compact";          // compact | covering
    std::string big_m = "top_n1_tight";
    double big_m_value = 0.0;
    std::string svi = "off";                 // off | basic | cardinality
    bool svi_cutoff = false;                 // SVI mode, compact: add the lazy objective cutoff
                                             // obj >= f_best + step at every new external incumbent
    double time_limit = 300.0;
    int threads = 1;
    std::vector<std::pair<std::string, std::string>> gurobi_params;
    std::string log_file;                    // Gurobi log (empty = none)
    bool lp_bound = false;                   // compact: solve the LP relaxation before the MIP
    double lp_time_limit = -1.0;             // time limit of that LP; < 0: time_limit
};

struct Result {
    std::string status;                      // OPTIMAL, TIME_LIMIT, ..., ERROR
    double objective = NaN;
    double bound = NaN;
    double gap = NaN;
    double root_bound = NaN;
    double lp_bound = NaN, lp_time = NaN;    // LP relaxation of the compact model (Config::lp_bound)
    double nodes = 0;
    // time per component (seconds)
    double build_time = 0, solver_time = 0;
    // supervalid inequalities
    long svis = 0, evaluated = 0;
    double time_to_best = NaN;
    // SVI mode: how optimality was proved, "infeasible" (remaining search exhausted),
    // "support" (cardinality SVI with F + Q_|supp| <= f_best: no decision improves),
    // "bound" (upper bound U of the remaining search <= best evaluated value, see
    // bound_certifies) or "-" (not proved); empty without SVIs
    std::string certified_by;
    double search_bound = NaN;               // SVI mode: U at the stop (Gurobi bound), NaN if none
    // solution
    std::vector<int> interdicted;
    double true_value = NaN;
    double penalized_value = NaN;
    bool big_m_exact = false;
    bool valid = false;
    std::string error;
};

Result solve(const Instance& inst, const BigM& big_m, const Config& cfg, GRBEnv& env);

// SVI mode: every decision cut off so far has value <= f_best (the best evaluated
// value) and every remaining one has value <= U (Gurobi's bound on the remaining
// search), so f_best is optimal if U <= f_best. Tolerance: with eps =
// 1e-6 max(1, |f_best|), U <= f_best + eps; with integer lengths (integer
// objective values) any improvement is >= f_best + 1, so U < f_best + 1 - eps,
// i.e. floor(U + eps) <= f_best.
bool bound_certifies(double U, double f_best, bool integral);

// Right-hand side of the optional objective cutoff obj >= f_best + step
// (Config::svi_cutoff): step = 0.5 with integer objective values (any improvement
// is >= f_best + 1), otherwise 1e-6 max(1, |f_best|).
double cutoff_rhs(double f_best, bool integral);

// Throws if cfg.gurobi_params contains a parameter that is unsafe with SVIs
// (Cutoff, BestObjStop, BestBdStop, LazyConstraints): the SVI search ends
// infeasible and its status must not depend on objective-based pruning.
void check_svi_params(const Config& cfg);

}  // namespace apsp
