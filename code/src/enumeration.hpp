// Enumeration of feasible interdiction sets and brute-force optimum.
#pragma once

#include <functional>
#include <vector>

#include "instance.hpp"
#include "shortest_paths.hpp"

namespace apsp {

// Calls visit(set) for every maximal feasible interdiction set (sum of costs
// <= budget, no further arc fits); for general costs some non-maximal sets
// may also be visited, which is harmless for max-type computations.  If
// must_contain >= 0, only sets containing that arc are visited.  The visitor
// returns false to stop the enumeration.
void for_each_interdiction(const Instance& inst, int must_contain,
                           const std::function<bool(const std::vector<int>&)>& visit);

// Largest number of arcs in a feasible interdiction set.
int max_arcs_per_interdiction(const Instance& inst);

struct BruteForce {
    double value = 0.0;
    std::vector<int> arcs;
    double seconds = 0.0;
    long evaluated = 0;      // interdiction sets evaluated (one APSP each)
    bool complete = true;    // false if stopped by the time limit
};

// Enumeration of the maximal feasible interdiction sets with one APSP
// computation each; stops after time_limit seconds (then value is the best
// value found and complete = false).
BruteForce brute_force_optimum(const Instance& inst, double time_limit = INF);

}  // namespace apsp
