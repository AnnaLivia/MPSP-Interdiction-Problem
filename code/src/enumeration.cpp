#include "enumeration.hpp"

#include <algorithm>
#include <chrono>
#include <numeric>

#include "shortest_paths.hpp"

namespace apsp {

void for_each_interdiction(const Instance& inst, int must_contain,
                           const std::function<bool(const std::vector<int>&)>& visit) {
    int budget = inst.budget;
    std::vector<int> chosen;
    if (must_contain >= 0) {
        if (inst.arcs[must_contain].cost > budget) return;
        chosen.push_back(must_contain);
        budget -= inst.arcs[must_contain].cost;
    }
    std::vector<int> rest;
    for (int a = 0; a < inst.m(); ++a)
        if (a != must_contain) rest.push_back(a);
    std::stable_sort(rest.begin(), rest.end(),
                     [&](int a, int b) { return inst.arcs[a].cost < inst.arcs[b].cost; });

    bool stop = false;
    std::function<void(size_t, int)> recurse = [&](size_t start, int residual) {
        bool extended = false;
        for (size_t i = start; i < rest.size() && !stop; ++i) {
            int c = inst.arcs[rest[i]].cost;
            if (c > residual) break;            // rest is sorted by cost
            extended = true;
            chosen.push_back(rest[i]);
            recurse(i + 1, residual - c);
            chosen.pop_back();
        }
        if (!extended && !stop && !visit(chosen)) stop = true;
    };
    recurse(0, budget);
}

int max_arcs_per_interdiction(const Instance& inst) {
    std::vector<int> costs;
    for (const Arc& a : inst.arcs) costs.push_back(a.cost);
    std::sort(costs.begin(), costs.end());
    int total = 0, count = 0;
    for (int c : costs) {
        if (total + c > inst.budget) break;
        total += c;
        ++count;
    }
    return count;
}

BruteForce brute_force_optimum(const Instance& inst, double time_limit) {
    auto t0 = std::chrono::steady_clock::now();
    BruteForce best;
    best.value = -INF;
    std::vector<char> removed(inst.m(), 0);
    for_each_interdiction(inst, -1, [&](const std::vector<int>& set) {
        for (int a : set) removed[a] = 1;
        double v = apsp_value(inst, removed);
        for (int a : set) removed[a] = 0;
        ++best.evaluated;
        if (v > best.value + 1e-9) {
            best.value = v;
            best.arcs = set;
        }
        if ((best.evaluated & 15) == 0 &&
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > time_limit) {
            best.complete = false;
            return false;
        }
        return true;
    });
    best.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return best;
}

}  // namespace apsp
