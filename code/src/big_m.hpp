// Big-M values M_aw of the penalty reformulation. By default M = threshold,
// which is valid (same distances as with the arcs removed); strict = true adds
// a margin (M > threshold), so that no optimal follower response uses an
// interdicted arc.
//
//   sum_all             M > sum of all lengths
//   uniform             M_a = n * max length, 0 if c_a > b    (Israeli & Wood)
//   top_n1              M > Lambda (sum of the n-1 largest lengths)
//   top_n1_tight        M_a > Lambda - l_a                     (Corollary 5.2)
//   longest_path        M_a > delta_uv                         (exponential)
//   longest_path_tight  M_a > UB(delta_uv) - l_uv              (Lemma 1; UB = dual bound of a
//                       longest-path MIP per arc, stopped after mip_time seconds)
//   longest_path_tight_enum  same with delta_uv by DFS enumeration (for tests)
//   robust_detour       M_a > D_a^rob - l_a, 0 if c_a > b      (Proposition 5.4, enumeration)
//   single_detour       M_aw > D_a - l_a if a in T_w, else 0   (5.3, only one interdicted arc)
//   value               user-given constant
#pragma once

#include <stdexcept>
#include <string>
#include <vector>

#include "instance.hpp"

namespace apsp {

struct BigMTooExpensive : std::runtime_error {
    using std::runtime_error::runtime_error;
};

struct BigM {
    std::string rule;
    bool root_dependent = false;
    std::vector<double> values;   // values[w * m + a]
    int m = 0;
    double seconds = 0.0;

    const double* row(int w) const { return values.data() + (root_dependent ? w * m : 0); }
    double at(int w, int a) const { return row(w)[a]; }
    double max() const;
};

const std::vector<std::string>& big_m_rules();

// Throws BigMTooExpensive when an exact rule exceeds time_limit seconds and
// std::invalid_argument when a rule does not apply to the instance.
BigM compute_big_m(const Instance& inst, const std::string& rule, double value = 0.0,
                   double time_limit = 60.0, bool force = false, double mip_time = 10.0,
                   bool strict = false);

// Destination-aware rules for a pair set (MPSP), destinations[w] = T_w:
//   dtop:  M_aw = min(rooted_top,  max_{t in T_w} max(0, sigma(w,t) - d(w,u) - l_a - d(v,t)))
//   dflow: M_aw = min(rooted_flow, max_{t in T_w} max(0, B(w,t) - d(w,u) - l_a - d(v,t)))
// with B(w,t) = min(mu(w,t), sigma(w,t)) as in rooted_flow and d = d_G; 0 if
// w = v, c_a > b or T_w is empty. Only the rows of the roots with T_w nonempty
// are computed; if baseline is given, it receives these rows of rooted_top /
// rooted_flow (the other rows are 0).
BigM compute_destination_big_m(const Instance& inst, const std::string& rule,
                               const std::vector<std::vector<int>>& destinations, double time_limit = 60.0,
                               BigM* baseline = nullptr);

// Distribution of the penalties used by the compact formulation: the entries
// (a,w) with c_a <= b and w != head(a), restricted to the roots with
// roots[w] != 0 if roots is given. NaN if there is no such entry.
struct BigMStats {
    long entries = 0;
    double mean, median, zero_share;
};
BigMStats big_m_stats(const Instance& inst, const BigM& bm, const std::vector<char>* roots = nullptr);

// B[w][v] >= d^I(w,v) for every feasible interdiction set I (v != w): the
// smaller of the surviving-path bound mu(w,v) and sigma(w,v), as in rooted_flow.
std::vector<std::vector<double>> distance_upper_bounds(const Instance& inst);

}  // namespace apsp
