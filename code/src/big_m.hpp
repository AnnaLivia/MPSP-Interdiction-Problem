// Penalty values M_aw used by the compact formulations in the paper.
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

// All-pairs penalty rules used in the experiments:
// uniform, top_n1_tight, flow, rooted_top, rooted_flow, and rooted_detour.
// rooted_detour is exact and may throw BigMTooExpensive when its time limit is
// exceeded; the other rules are polynomial.
BigM compute_big_m(const Instance& inst, const std::string& rule, double time_limit = 60.0);

// Destination-aware rules for a pair set (MPSP), destinations[w] = T_w:
// dtop:  M_aw = min(rooted_top,  max_{t in T_w} max(0, sigma(w,t) - d(w,u) - l_a - d(v,t)))
// dflow: M_aw = min(rooted_flow, max_{t in T_w} max(0, B(w,t) - d(w,u) - l_a - d(v,t)))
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

}  // namespace apsp
