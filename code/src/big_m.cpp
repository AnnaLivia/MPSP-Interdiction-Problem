#include "big_m.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <utility>

#include "shortest_paths.hpp"

namespace apsp {

namespace {

using Clock = std::chrono::steady_clock;

// sigma_a: sum of the n-1 largest arc lengths that a simple s-t path avoiding
// the excluded arc may use (no arc entering s, no arc leaving t).
double sigma_for(const Instance& inst, int s, int t, int excluded) {
    std::vector<double> len;
    for (int e = 0; e < inst.m(); ++e) {
        const Arc& a = inst.arcs[e];
        if (e == excluded || a.head == s || a.tail == t) continue;
        len.push_back(a.length);
    }
    const size_t k = std::min<size_t>(inst.n - 1, len.size());
    std::partial_sort(len.begin(), len.begin() + k, len.end(), std::greater<>());
    return std::accumulate(len.begin(), len.begin() + k, 0.0);
}

// Visits every nonempty feasible interdiction set.
void for_each_feasible_set(const Instance& inst, Clock::time_point deadline,
                           const std::function<void(const std::vector<int>&)>& visit) {
    std::vector<int> set;
    long long counter = 0;
    std::function<void(int, int)> rec = [&](int start, int budget_left) {
        for (int a = start; a < inst.m(); ++a) {
            if (inst.arcs[a].cost > budget_left) continue;
            if ((++counter & 0xFF) == 0 && Clock::now() > deadline)
                throw BigMTooExpensive("rooted_detour: time limit exceeded");
            set.push_back(a);
            visit(set);
            rec(a + 1, budget_left - static_cast<int>(inst.arcs[a].cost));
            set.pop_back();
        }
    };
    rec(0, inst.budget);
}

// Upper bound on d_{G-J}(s,t) over all arc sets J with c(J) <= budget_left
// and excluded not in J (excluded is removed from the graph as well).
double disjoint_paths_bound(const Instance& inst, int s, int t, int excluded, int budget_left) {
    const int n = inst.n, m = inst.m();
    int cmin = 1 << 30, removable = 0;
    for (int e = 0; e < m; ++e) {
        cmin = std::min(cmin, inst.arcs[e].cost);
        if (e != excluded && inst.arcs[e].cost <= budget_left) ++removable;
    }
    const int units = budget_left >= 0 ? std::min(budget_left / cmin, removable) + 1 : 1;
    // Residual graph: arc 2e forward, arc 2e+1 backward.
    std::vector<int> cap(2 * m, 0), head(2 * m), tail(2 * m);
    std::vector<double> cost(2 * m);
    std::vector<std::vector<int>> out(n);
    for (int e = 0; e < m; ++e) {
        const Arc& a = inst.arcs[e];
        if (e == excluded) continue;
        cap[2 * e] = a.cost <= budget_left ? 1 : units;
        head[2 * e] = a.head;
        tail[2 * e] = a.tail;
        cost[2 * e] = a.length;
        head[2 * e + 1] = a.tail;
        tail[2 * e + 1] = a.head;
        cost[2 * e + 1] = -a.length;
        out[a.tail].push_back(2 * e);
        out[a.head].push_back(2 * e + 1);
    }
    std::vector<double> pot(n, 0.0), dist(n);
    std::vector<int> pred(n);
    for (int k = 0; k < units; ++k) {
        std::fill(dist.begin(), dist.end(), INF);
        std::fill(pred.begin(), pred.end(), -1);
        dist[s] = 0.0;
        std::priority_queue<std::pair<double, int>, std::vector<std::pair<double, int>>,
                            std::greater<>> pq;
        pq.push({0.0, s});
        while (!pq.empty()) {
            auto [d, x] = pq.top();
            pq.pop();
            if (d > dist[x] + 1e-12) continue;
            for (int r : out[x]) {
                if (cap[r] <= 0) continue;
                const int y = head[r];
                const double nd = d + cost[r] + pot[x] - pot[y];
                if (nd < dist[y] - 1e-12) {
                    dist[y] = nd;
                    pred[y] = r;
                    pq.push({nd, y});
                }
            }
        }
        if (dist[t] == INF) return INF;
        for (int x = 0; x < n; ++x)
            if (dist[x] < INF) pot[x] += dist[x];
        for (int y = t; y != s; y = tail[pred[y]]) {
            cap[pred[y]] -= 1;
            cap[pred[y] ^ 1] += 1;
        }
    }
    // Flow on the original arcs and decomposition into units paths.
    std::vector<int> flow(m, 0);
    for (int e = 0; e < m; ++e)
        if (e != excluded) flow[e] = cap[2 * e + 1];
    double longest = 0.0;
    for (int k = 0; k < units; ++k) {
        double len = 0.0;
        int x = s, steps = 0;
        while (x != t && steps++ <= m) {
            int next = -1;
            for (int r : out[x])
                if ((r & 1) == 0 && flow[r / 2] > 0) {
                    next = r / 2;
                    break;
                }
            if (next < 0) return INF;
            flow[next] -= 1;
            len += inst.arcs[next].length;
            x = inst.arcs[next].head;
        }
        longest = std::max(longest, len);
    }
    return longest;
}

std::vector<std::vector<double>> all_pairs(const Instance& inst, const std::vector<double>& w) {
    Dijkstra dj(inst);
    std::vector<std::vector<double>> d(inst.n);
    for (int s = 0; s < inst.n; ++s) {
        dj.run(s, w);
        d[s] = dj.dist();
    }
    return d;
}

// F_a = min(mu_a, sigma_a) for arcs with c_a <= b (zero otherwise).
std::vector<double> flow_arc_bounds(const Instance& inst, Clock::time_point deadline) {
    std::vector<double> fa(inst.m(), 0.0);
    for (int a = 0; a < inst.m(); ++a) {
        if (Clock::now() > deadline) throw BigMTooExpensive("flow: time limit exceeded");
        const Arc& e = inst.arcs[a];
        if (e.cost > inst.budget) continue;
        const double f = disjoint_paths_bound(inst, e.tail, e.head, a, inst.budget - e.cost);
        fa[a] = std::min(f, sigma_for(inst, e.tail, e.head, a));
    }
    return fa;
}

// B(w,v) = min(mu(w,v), sigma(w,v)), with B(w,w)=0.
std::vector<double> distance_upper_bound_row(const Instance& inst, int w, Clock::time_point deadline) {
    std::vector<double> bound(inst.n, 0.0);
    for (int v = 0; v < inst.n; ++v) {
        if (v == w) continue;
        if (Clock::now() > deadline) throw BigMTooExpensive("rooted_flow: time limit exceeded");
        bound[v] = std::min(disjoint_paths_bound(inst, w, v, -1, inst.budget),
                            sigma_for(inst, w, v, -1));
    }
    return bound;
}

}  // namespace

double BigM::max() const {
    return values.empty() ? 0.0 : *std::max_element(values.begin(), values.end());
}

BigM compute_destination_big_m(const Instance& inst, const std::string& rule,
                               const std::vector<std::vector<int>>& destinations, double time_limit,
                               BigM* baseline) {
    if (rule != "dtop" && rule != "dflow")
        throw std::invalid_argument("unknown destination-aware rule '" + rule + "'");
    const auto t0 = Clock::now();
    const auto deadline = t0 + std::chrono::duration_cast<Clock::duration>(
                                      std::chrono::duration<double>(time_limit));
    const int n = inst.n, m = inst.m();
    const bool flow = rule == "dflow";
    BigM bm, base;
    bm.rule = rule;
    base.rule = flow ? "rooted_flow" : "rooted_top";
    bm.m = base.m = m;
    bm.root_dependent = base.root_dependent = true;
    bm.values.assign(static_cast<size_t>(n) * m, 0.0);
    base.values.assign(static_cast<size_t>(n) * m, 0.0);

    std::vector<double> arc_bound(m);
    if (flow) {
        arc_bound = flow_arc_bounds(inst, deadline);
    } else {
        for (int a = 0; a < m; ++a)
            arc_bound[a] = sigma_for(inst, inst.arcs[a].tail, inst.arcs[a].head, a);
    }
    const auto dg = all_pairs(inst, removal_weights(inst, {}));
    for (int w = 0; w < n; ++w) {
        if (destinations[w].empty()) continue;
        std::vector<double> bound(n, 0.0);
        if (flow) {
            bound = distance_upper_bound_row(inst, w, deadline);
        } else {
            for (int t = 0; t < n; ++t)
                if (t != w) bound[t] = sigma_for(inst, w, t, -1);
        }
        for (int a = 0; a < m; ++a) {
            const Arc& e = inst.arcs[a];
            if (e.cost > inst.budget || w == e.head) continue;
            const double base_value =
                std::max(0.0, std::min(arc_bound[a], bound[e.head] - dg[w][e.tail]) - e.length);
            double destination_value = 0.0;
            for (int t : destinations[w])
                destination_value =
                    std::max(destination_value, bound[t] - dg[w][e.tail] - e.length - dg[e.head][t]);
            base.values[static_cast<size_t>(w) * m + a] = base_value;
            bm.values[static_cast<size_t>(w) * m + a] = std::min(base_value, destination_value);
        }
    }
    bm.seconds = base.seconds = std::chrono::duration<double>(Clock::now() - t0).count();
    if (baseline) *baseline = std::move(base);
    return bm;
}

BigMStats big_m_stats(const Instance& inst, const BigM& bm, const std::vector<char>* roots) {
    std::vector<double> values;
    for (int w = 0; w < inst.n; ++w) {
        if (roots && !(*roots)[w]) continue;
        for (int a = 0; a < inst.m(); ++a)
            if (inst.arcs[a].cost <= inst.budget && inst.arcs[a].head != w)
                values.push_back(bm.at(w, a));
    }
    BigMStats stats;
    stats.entries = static_cast<long>(values.size());
    stats.mean = stats.median = stats.zero_share = std::numeric_limits<double>::quiet_NaN();
    if (values.empty()) return stats;
    std::sort(values.begin(), values.end());
    const size_t k = values.size();
    stats.mean = std::accumulate(values.begin(), values.end(), 0.0) / k;
    stats.median = k % 2 ? values[k / 2] : 0.5 * (values[k / 2 - 1] + values[k / 2]);
    stats.zero_share = static_cast<double>(std::count(values.begin(), values.end(), 0.0)) / k;
    return stats;
}

BigM compute_big_m(const Instance& inst, const std::string& rule, double time_limit) {
    const auto t0 = Clock::now();
    const auto deadline = t0 + std::chrono::duration_cast<Clock::duration>(
                                      std::chrono::duration<double>(time_limit));
    const int m = inst.m(), n = inst.n;
    BigM bm;
    bm.rule = rule;
    bm.m = m;
    std::vector<double> per_arc(m, 0.0);

    if (rule == "uniform") {
        double lmax = 0.0;
        for (const Arc& a : inst.arcs) lmax = std::max(lmax, a.length);
        for (int a = 0; a < m; ++a)
            if (inst.arcs[a].cost <= inst.budget) per_arc[a] = n * lmax;
    } else if (rule == "top_n1_tight") {
        for (int a = 0; a < m; ++a) {
            const Arc& e = inst.arcs[a];
            if (e.cost <= inst.budget)
                per_arc[a] = std::max(0.0, sigma_for(inst, e.tail, e.head, a) - e.length);
        }
    } else if (rule == "flow" || rule == "rooted_flow") {
        const std::vector<double> fa = flow_arc_bounds(inst, deadline);
        if (rule == "flow") {
            for (int a = 0; a < m; ++a)
                if (inst.arcs[a].cost <= inst.budget)
                    per_arc[a] = std::max(0.0, fa[a] - inst.arcs[a].length);
        } else {
            bm.root_dependent = true;
            bm.values.assign(static_cast<size_t>(n) * m, 0.0);
            const auto dg = all_pairs(inst, removal_weights(inst, {}));
            std::vector<std::vector<double>> bound(n);
            for (int w = 0; w < n; ++w)
                bound[w] = distance_upper_bound_row(inst, w, deadline);
            for (int a = 0; a < m; ++a) {
                const Arc& e = inst.arcs[a];
                if (e.cost > inst.budget) continue;
                for (int w = 0; w < n; ++w) {
                    if (w == e.head) continue;
                    const double upper = std::min(fa[a], bound[w][e.head] - dg[w][e.tail]);
                    bm.values[static_cast<size_t>(w) * m + a] = std::max(0.0, upper - e.length);
                }
            }
        }
    } else if (rule == "rooted_top" || rule == "rooted_detour") {
        bm.root_dependent = true;
        bm.values.assign(static_cast<size_t>(n) * m, 0.0);
        std::vector<double> bound(static_cast<size_t>(n) * m, -INF);
        auto at = [&](int w, int a) -> double& { return bound[static_cast<size_t>(w) * m + a]; };
        if (rule == "rooted_detour") {
            std::vector<char> removed(m, 0);
            for_each_feasible_set(inst, deadline, [&](const std::vector<int>& set) {
                for (int a : set) removed[a] = 1;
                const auto d = all_pairs(inst, removal_weights(inst, removed));
                for (int a : set) removed[a] = 0;
                for (int a : set) {
                    const int u = inst.arcs[a].tail, v = inst.arcs[a].head;
                    for (int w = 0; w < n; ++w) {
                        if (d[w][v] == INF || d[w][u] == INF)
                            throw std::invalid_argument(
                                "Assumption 2 violated: a feasible interdiction disconnects the graph");
                        at(w, a) = std::max(at(w, a), d[w][v] - d[w][u]);
                    }
                }
            });
        } else {
            const auto dg = all_pairs(inst, removal_weights(inst, {}));
            std::vector<double> sigma_arc(m);
            for (int a = 0; a < m; ++a)
                sigma_arc[a] = sigma_for(inst, inst.arcs[a].tail, inst.arcs[a].head, a);
            std::vector<std::vector<double>> sigma(n, std::vector<double>(n, 0.0));
            for (int w = 0; w < n; ++w)
                for (int v = 0; v < n; ++v)
                    if (v != w) sigma[w][v] = sigma_for(inst, w, v, -1);
            for (int a = 0; a < m; ++a) {
                const int u = inst.arcs[a].tail, v = inst.arcs[a].head;
                for (int w = 0; w < n; ++w)
                    at(w, a) = w == v ? 0.0 : std::min(sigma_arc[a], sigma[w][v] - dg[w][u]);
            }
        }
        for (int a = 0; a < m; ++a) {
            if (inst.arcs[a].cost > inst.budget) continue;
            for (int w = 0; w < n; ++w)
                if (at(w, a) > -INF)
                    bm.values[static_cast<size_t>(w) * m + a] =
                        std::max(0.0, at(w, a) - inst.arcs[a].length);
        }
    } else {
        throw std::invalid_argument("unknown penalty rule '" + rule + "'");
    }

    if (!bm.root_dependent) bm.values = std::move(per_arc);
    bm.seconds = std::chrono::duration<double>(Clock::now() - t0).count();
    return bm;
}

}  // namespace apsp
