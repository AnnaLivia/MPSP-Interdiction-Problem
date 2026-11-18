// Exact methods for APSP interdiction on top of Gurobi:
//   compact   single-level MILP (6) of the paper
//   benders   Branch-and-Benders-Cut on the master (7), cuts separated with n Dijkstra
//   covering  covering decomposition of Israeli & Wood (master with SVIs only)
// Supervalid inequalities (Section 4.2) can be added to all three (always on
// for covering).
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
    std::string model = "compact";          // compact | benders | covering
    std::string big_m = "top_n1_tight";
    double big_m_value = 0.0;
    std::string separation = "none";         // none | root | all | freq (Benders, fractional points)
    int frac_freq = 10;                      // for separation = freq
    int max_root_rounds = 0;                 // 0 = unlimited
    double min_violation = 1e-4;             // relative, fractional cuts
    double int_tolerance = 1e-6;             // absolute, integer cuts
    int max_cuts_per_round = 0;              // 0 = all violated roots
    bool cache = true;                       // reuse subproblems at repeated integer points
    std::string frac_cut_type = "lazy";      // lazy | user
    std::string cut_coefficients = "standard";  // standard | tree (Benders, Appendix C of the paper)
    std::string initial_cuts = "nominal";    // nominal | nominal+heuristic
    bool warmstart = false;
    std::string heuristic = "betweenness";   // betweenness | greedy
    std::string svi = "off";                 // off | basic | cardinality
    bool svi_cutoff = false;                 // SVI mode, compact/benders: add the lazy objective cutoff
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
    double heuristic_time = 0, build_time = 0, solver_time = 0;
    double sep_time_integer = 0, sep_time_fractional = 0;
    // Benders
    long cuts_integer = 0, cuts_fractional = 0, fractional_rounds = 0, root_rounds = 0, cache_hits = 0;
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

// B[w][t] >= d^I(w,t) for every feasible interdiction set I: the smaller of
// distance_upper_bounds and the distances from w with every interdictable arc
// lengthened by M(a,w) (penalized distances are nondecreasing in x).
std::vector<std::vector<double>> cut_distance_bounds(const Instance& inst, const BigM& bm);

// Tree coefficients of the Benders cut of root w for the shortest-path tree y:
// g_a = sum over the destinations t whose tree path uses a of
// min(M(a,w), max(0, Bw[t] - len(w..t))), with len along the tree. Valid for
// every feasible interdiction and componentwise at most M(a,w) y_a.
std::vector<double> tree_cut_coefficients(const Instance& inst, const BigM& bm, int w, const SparseFlow& y,
                                          const std::vector<double>& Bw);

}  // namespace apsp
