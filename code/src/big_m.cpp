#include "big_m.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>

#include "enumeration.hpp"
#include "gurobi_c++.h"
#include "shortest_paths.hpp"

namespace apsp {

namespace {

using Clock = std::chrono::steady_clock;

// Added to every threshold only with strict big-M values (M > beta instead of
// M >= beta); the default M = beta is already valid (Definition 1 of the paper).
double margin(const Instance& inst, bool strict) {
    if (!strict) return 0.0;
    if (inst.integer_lengths()) return 1.0;
    double mx = 1.0;
    for (const Arc& a : inst.arcs) mx = std::max(mx, a.length);
    return 1e-6 * mx;
}

// Longest simple path lengths from every source (DFS enumeration).
std::vector<std::vector<double>> longest_simple_paths(const Instance& inst, Clock::time_point deadline) {
    std::vector<std::vector<double>> best(inst.n, std::vector<double>(inst.n, -INF));
    std::vector<char> on_path(inst.n, 0);
    long long counter = 0;
    for (int s = 0; s < inst.n; ++s) {
        best[s][s] = 0.0;
        std::function<void(int, double)> dfs = [&](int u, double d) {
            on_path[u] = 1;
            for (int a : inst.out[u]) {
                int v = inst.arcs[a].head;
                if (on_path[v]) continue;
                if ((++counter & 0xFFFF) == 0 && Clock::now() > deadline)
                    throw BigMTooExpensive("longest_path: time limit exceeded");
                double nd = d + inst.arcs[a].length;
                if (nd > best[s][v]) best[s][v] = nd;
                dfs(v, nd);
            }
            on_path[u] = 0;
        };
        dfs(s, 0.0);
    }
    return best;
}

// Upper bound on the longest simple s-t path from a MILP (flow from s to t,
// in-degree at most one, MTZ subtour elimination). The dual bound is used, so
// stopping the MILP early still gives a valid bound.
double longest_path_bound(const Instance& inst, GRBEnv& env, int s, int t, double mip_time,
                          Clock::time_point deadline, int excluded = -1) {
    const int n = inst.n, m = inst.m();
    double left = std::chrono::duration<double>(deadline - Clock::now()).count();
    if (left <= 0) throw BigMTooExpensive("longest_path: time limit exceeded");
    GRBModel model(env);
    model.set(GRB_IntAttr_ModelSense, GRB_MAXIMIZE);
    model.set(GRB_DoubleParam_TimeLimit, std::min(mip_time, left));
    std::vector<GRBVar> z(m);
    for (int e = 0; e < m; ++e) {
        bool allowed = inst.arcs[e].head != s && inst.arcs[e].tail != t && e != excluded;
        z[e] = model.addVar(0.0, allowed ? 1.0 : 0.0, inst.arcs[e].length, GRB_BINARY);
    }
    std::vector<GRBVar> p(n);
    for (int i = 0; i < n; ++i) p[i] = model.addVar(0.0, i == s ? 0.0 : n - 1.0, 0.0, GRB_CONTINUOUS);
    std::vector<GRBLinExpr> out(n), in(n);
    for (int e = 0; e < m; ++e) {
        out[inst.arcs[e].tail] += z[e];
        in[inst.arcs[e].head] += z[e];
    }
    for (int i = 0; i < n; ++i) {
        model.addConstr(out[i] - in[i] == (i == s ? 1.0 : i == t ? -1.0 : 0.0));
        model.addConstr(in[i] <= 1.0);
    }
    for (int e = 0; e < m; ++e) {
        const int i = inst.arcs[e].tail, j = inst.arcs[e].head;
        if (j != s) model.addConstr(p[j] >= p[i] + 1.0 - n * (1.0 - z[e]));
    }
    model.optimize();
    const int status = model.get(GRB_IntAttr_Status);
    if (status == GRB_INFEASIBLE || status == GRB_INF_OR_UNBD) return -INF;   // no such path
    double bound = model.get(GRB_DoubleAttr_ObjBound);
    if (inst.integer_lengths()) bound = std::floor(bound + 1e-6);
    return bound;
}

GRBEnv quiet_env() {
    GRBEnv env(true);
    env.set(GRB_IntParam_OutputFlag, 0);
    env.set(GRB_IntParam_Threads, 1);
    env.start();
    return env;
}

// Upper bound on lambda_a, the longest simple u-v path that does not use the arc
// a = (u,v), for every interdictable arc (-INF for the others).
std::vector<double> longest_path_bounds_mip(const Instance& inst, double mip_time,
                                            Clock::time_point deadline) {
    std::vector<double> ub(inst.m(), -INF);
    GRBEnv env = quiet_env();
    for (int a = 0; a < inst.m(); ++a)
        if (inst.arcs[a].cost <= inst.budget)
            ub[a] = longest_path_bound(inst, env, inst.arcs[a].tail, inst.arcs[a].head, mip_time,
                                       deadline, a);
    return ub;
}

// lambda_a by DFS enumeration (for tests).
double longest_simple_path_excluding(const Instance& inst, int s, int t, int excluded,
                                     Clock::time_point deadline) {
    std::vector<char> on_path(inst.n, 0);
    double best = -INF;
    long long counter = 0;
    std::function<void(int, double)> dfs = [&](int u, double d) {
        if (u == t) { best = std::max(best, d); return; }
        on_path[u] = 1;
        for (int a : inst.out[u]) {
            if (a == excluded) continue;
            int v = inst.arcs[a].head;
            if (on_path[v]) continue;
            if ((++counter & 0xFFFF) == 0 && Clock::now() > deadline)
                throw BigMTooExpensive("longest_path: time limit exceeded");
            dfs(v, d + inst.arcs[a].length);
        }
        on_path[u] = 0;
    };
    dfs(s, 0.0);
    return best;
}

// sigma_a: sum of the n-1 largest lengths of the arcs that a simple s-t path
// avoiding `excluded` may use (no arc entering s, no arc leaving t).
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

// Visits every nonempty feasible interdiction set (all of them, not only the
// maximal ones).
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

// Upper bound on d_{G-J}(s,t) over all arc sets J with c(J) <= budget_left and
// excluded not in J (excluded is removed from the graph as well): k+1 paths
// from s to t that are disjoint on the removable arcs (c_e <= budget_left),
// k = min(floor(budget_left / c_min), number of removable arcs), survive in
// part any such J, so the longest of them bounds the distance. The cap on k
// keeps the number of units polynomial in the input size. The paths come
// from a min-cost flow of k+1 units (capacity 1 on removable arcs, k+1 on
// the others). Returns INF if the flow does not exist.
double disjoint_paths_bound(const Instance& inst, int s, int t, int excluded, int budget_left) {
    const int n = inst.n, m = inst.m();
    int cmin = 1 << 30, removable = 0;
    for (int e = 0; e < m; ++e) {
        cmin = std::min(cmin, inst.arcs[e].cost);
        if (e != excluded && inst.arcs[e].cost <= budget_left) ++removable;
    }
    const int units = budget_left >= 0 ? std::min(budget_left / cmin, removable) + 1 : 1;
    // residual graph: arc 2e forward, 2e+1 backward
    std::vector<int> cap(2 * m, 0), head(2 * m), tail(2 * m);
    std::vector<double> cost(2 * m);
    std::vector<std::vector<int>> out(n);
    for (int e = 0; e < m; ++e) {
        const Arc& a = inst.arcs[e];
        if (e == excluded) continue;
        cap[2 * e] = a.cost <= budget_left ? 1 : units;
        head[2 * e] = a.head; tail[2 * e] = a.tail; cost[2 * e] = a.length;
        head[2 * e + 1] = a.tail; tail[2 * e + 1] = a.head; cost[2 * e + 1] = -a.length;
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
                if (nd < dist[y] - 1e-12) { dist[y] = nd; pred[y] = r; pq.push({nd, y}); }
            }
        }
        if (dist[t] == INF) return INF;
        for (int x = 0; x < n; ++x) if (dist[x] < INF) pot[x] += dist[x];
        for (int y = t; y != s; y = tail[pred[y]]) { cap[pred[y]] -= 1; cap[pred[y] ^ 1] += 1; }
    }
    // flow on the original arcs and decomposition into `units` paths
    std::vector<int> flow(m, 0);
    for (int e = 0; e < m; ++e) if (e != excluded) flow[e] = cap[2 * e + 1];
    double longest = 0.0;
    for (int k = 0; k < units; ++k) {
        double len = 0.0;
        int x = s, steps = 0;
        while (x != t && steps++ <= m) {
            int next = -1;
            for (int r : out[x]) if ((r & 1) == 0 && flow[r / 2] > 0) { next = r / 2; break; }
            if (next < 0) return INF;   // should not happen
            flow[next] -= 1;
            len += inst.arcs[next].length;
            x = inst.arcs[next].head;
        }
        longest = std::max(longest, len);
    }
    return longest;
}

// All-pairs distances d[s][t] of G with arc weights w.
std::vector<std::vector<double>> all_pairs(const Instance& inst, const std::vector<double>& w) {
    Dijkstra dj(inst);
    std::vector<std::vector<double>> d(inst.n);
    for (int s = 0; s < inst.n; ++s) {
        dj.run(s, w);
        d[s] = dj.dist();
    }
    return d;
}

// F_a = min(mu_a, sigma_a) for the arcs with c_a <= b (0 for the others): the
// bound on eta_a of the rules flow and rooted_flow.
std::vector<double> flow_arc_bounds(const Instance& inst, Clock::time_point deadline) {
    std::vector<double> fa(inst.m(), 0.0);
    for (int a = 0; a < inst.m(); ++a) {
        if (Clock::now() > deadline) throw BigMTooExpensive("flow: time limit exceeded");
        const Arc& e = inst.arcs[a];
        if (e.cost > inst.budget) continue;
        double f = disjoint_paths_bound(inst, e.tail, e.head, a, inst.budget - e.cost);
        fa[a] = std::min(f, sigma_for(inst, e.tail, e.head, a));
    }
    return fa;
}

// Row w of distance_upper_bounds: B(w,v) = min(mu(w,v), sigma(w,v)), 0 for v = w.
std::vector<double> distance_upper_bound_row(const Instance& inst, int w, Clock::time_point deadline) {
    std::vector<double> B(inst.n, 0.0);
    for (int v = 0; v < inst.n; ++v) {
        if (v == w) continue;
        if (Clock::now() > deadline) throw BigMTooExpensive("rooted_flow: time limit exceeded");
        B[v] = std::min(disjoint_paths_bound(inst, w, v, -1, inst.budget), sigma_for(inst, w, v, -1));
    }
    return B;
}

}  // namespace

std::vector<std::vector<double>> distance_upper_bounds(const Instance& inst) {
    std::vector<std::vector<double>> B(inst.n);
    for (int w = 0; w < inst.n; ++w) B[w] = distance_upper_bound_row(inst, w, Clock::time_point::max());
    return B;
}

double BigM::max() const {
    return values.empty() ? 0.0 : *std::max_element(values.begin(), values.end());
}

BigM compute_destination_big_m(const Instance& inst, const std::string& rule,
                               const std::vector<std::vector<int>>& destinations, double time_limit,
                               BigM* baseline) {
    if (rule != "dtop" && rule != "dflow") throw std::invalid_argument("unknown destination-aware rule '" + rule + "'");
    auto t0 = Clock::now();
    auto deadline = t0 + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(time_limit));
    const int n = inst.n, m = inst.m();
    const bool flow = rule == "dflow";
    BigM bm, base;
    bm.rule = rule;
    base.rule = flow ? "rooted_flow" : "rooted_top";
    bm.m = base.m = m;
    bm.root_dependent = base.root_dependent = true;
    bm.values.assign(static_cast<size_t>(n) * m, 0.0);
    base.values.assign(static_cast<size_t>(n) * m, 0.0);
    // The baseline rooted_top / rooted_flow and the bounds B(w,t) (sigma(w,t), or
    // min(mu(w,t), sigma(w,t))) are computed only for the roots with T_w nonempty:
    // the other rows are 0 (empty maximum over T_w).
    std::vector<double> arc_bound(m);   // sigma(a) or F_a
    if (flow) arc_bound = flow_arc_bounds(inst, deadline);
    else for (int a = 0; a < m; ++a) arc_bound[a] = sigma_for(inst, inst.arcs[a].tail, inst.arcs[a].head, a);
    auto dg = all_pairs(inst, removal_weights(inst, {}));
    for (int w = 0; w < n; ++w) {
        if (destinations[w].empty()) continue;
        std::vector<double> B(n, 0.0);
        if (flow) B = distance_upper_bound_row(inst, w, deadline);
        else for (int t = 0; t < n; ++t) if (t != w) B[t] = sigma_for(inst, w, t, -1);
        for (int a = 0; a < m; ++a) {
            const Arc& e = inst.arcs[a];
            if (e.cost > inst.budget || w == e.head) continue;
            // rooted_top / rooted_flow: max(0, min(sigma(a) or F_a, B(w,v) - d(w,u)) - l_a)
            const double b0 = std::max(0.0, std::min(arc_bound[a], B[e.head] - dg[w][e.tail]) - e.length);
            double dest = 0.0;
            for (int t : destinations[w])
                dest = std::max(dest, B[t] - dg[w][e.tail] - e.length - dg[e.head][t]);
            base.values[static_cast<size_t>(w) * m + a] = b0;
            bm.values[static_cast<size_t>(w) * m + a] = std::min(b0, dest);
        }
    }
    bm.seconds = base.seconds = std::chrono::duration<double>(Clock::now() - t0).count();
    if (baseline) *baseline = std::move(base);
    return bm;
}

BigMStats big_m_stats(const Instance& inst, const BigM& bm, const std::vector<char>* roots) {
    std::vector<double> v;
    for (int w = 0; w < inst.n; ++w) {
        if (roots && !(*roots)[w]) continue;
        for (int a = 0; a < inst.m(); ++a)
            if (inst.arcs[a].cost <= inst.budget && inst.arcs[a].head != w) v.push_back(bm.at(w, a));
    }
    BigMStats st;
    st.entries = static_cast<long>(v.size());
    st.mean = st.median = st.zero_share = std::numeric_limits<double>::quiet_NaN();
    if (v.empty()) return st;
    std::sort(v.begin(), v.end());
    const size_t k = v.size();
    st.mean = std::accumulate(v.begin(), v.end(), 0.0) / k;
    st.median = k % 2 ? v[k / 2] : 0.5 * (v[k / 2 - 1] + v[k / 2]);
    st.zero_share = static_cast<double>(std::count(v.begin(), v.end(), 0.0)) / k;
    return st;
}

const std::vector<std::string>& big_m_rules() {
    static const std::vector<std::string> rules = {
        "sum_all", "uniform", "top_n1", "top_n1_tight", "longest_path", "longest_path_tight",
        "longest_path_tight_enum", "robust_detour", "single_detour",
        "rooted_top", "rooted_path", "rooted_detour", "flow", "rooted_flow", "value"};
    return rules;
}

BigM compute_big_m(const Instance& inst, const std::string& rule, double value,
                   double time_limit, bool force, double mip_time, bool strict) {
    auto t0 = Clock::now();
    auto deadline = t0 + std::chrono::duration_cast<Clock::duration>(
                             std::chrono::duration<double>(time_limit));
    const int m = inst.m(), n = inst.n;
    const double eps = margin(inst, strict);
    BigM bm;
    bm.rule = rule;
    bm.m = m;
    std::vector<double> per_arc(m, 0.0);

    if (rule == "sum_all") {
        double s = 0.0;
        for (const Arc& a : inst.arcs) s += a.length;
        std::fill(per_arc.begin(), per_arc.end(), s + eps);
    } else if (rule == "uniform") {
        // M_a = n * max_e l_e (Israeli & Wood), 0 if c_a > b
        double lmax = 0.0;
        for (const Arc& a : inst.arcs) lmax = std::max(lmax, a.length);
        for (int a = 0; a < m; ++a)
            if (inst.arcs[a].cost <= inst.budget) per_arc[a] = n * lmax + eps;
    } else if (rule == "top_n1") {
        std::vector<double> len;
        for (const Arc& a : inst.arcs) len.push_back(a.length);
        std::sort(len.rbegin(), len.rend());
        double lambda = std::accumulate(len.begin(), len.begin() + std::min(n - 1, m), 0.0);
        for (int a = 0; a < m; ++a) per_arc[a] = lambda + eps;
    } else if (rule == "top_n1_tight") {
        // M_a = max(0, sigma_a - l_a), 0 if c_a > b
        for (int a = 0; a < m; ++a) {
            const Arc& e = inst.arcs[a];
            if (e.cost > inst.budget) continue;
            per_arc[a] = std::max(0.0, sigma_for(inst, e.tail, e.head, a) - e.length + eps);
        }
    } else if (rule == "longest_path_tight") {
        // M_a = max(0, UB(lambda_a) - l_a), 0 if c_a > b
        auto ub = longest_path_bounds_mip(inst, mip_time, deadline);
        for (int a = 0; a < m; ++a)
            if (inst.arcs[a].cost <= inst.budget && ub[a] > -INF)
                per_arc[a] = std::max(0.0, ub[a] - inst.arcs[a].length + eps);
    } else if (rule == "longest_path_tight_enum") {
        for (int a = 0; a < m; ++a) {
            const Arc& e = inst.arcs[a];
            if (e.cost > inst.budget) continue;
            double lam = longest_simple_path_excluding(inst, e.tail, e.head, a, deadline);
            if (lam > -INF) per_arc[a] = std::max(0.0, lam - e.length + eps);
        }
    } else if (rule == "longest_path") {
        auto delta = longest_simple_paths(inst, deadline);
        for (int a = 0; a < m; ++a) {
            const Arc& e = inst.arcs[a];
            per_arc[a] = delta[e.tail][e.head] + eps;
        }
    } else if (rule == "robust_detour") {
        std::vector<char> removed(m, 0);
        for (int a = 0; a < m; ++a) {
            const Arc& e = inst.arcs[a];
            double worst = -INF;
            for_each_interdiction(inst, a, [&](const std::vector<int>& set) {
                if (Clock::now() > deadline)
                    throw BigMTooExpensive("robust_detour: time limit exceeded");
                for (int b : set) removed[b] = 1;
                worst = std::max(worst, pair_distance(inst, e.tail, e.head, removed));
                for (int b : set) removed[b] = 0;
                return true;
            });
            if (worst == -INF) per_arc[a] = 0.0;             // c_a > b: never interdicted
            else if (worst == INF)
                throw std::invalid_argument("Assumption 2 violated: interdicting a set with arc " +
                                            inst.arc_label(a) + " disconnects its endpoints");
            else per_arc[a] = std::max(0.0, worst - e.length + eps);
        }
    } else if (rule == "single_detour") {
        if (max_arcs_per_interdiction(inst) > 1 && !force)
            throw std::invalid_argument(
                "single_detour is only proven for decisions with at most one interdicted arc");
        bm.root_dependent = true;
        bm.values.assign(static_cast<size_t>(n) * m, 0.0);
        std::vector<double> detour(m);
        std::vector<char> removed(m, 0);
        for (int a = 0; a < m; ++a) {
            removed[a] = 1;
            detour[a] = pair_distance(inst, inst.arcs[a].tail, inst.arcs[a].head, removed);
            removed[a] = 0;
        }
        Dijkstra dj(inst);
        std::vector<double> w = removal_weights(inst, {});
        for (int s = 0; s < n; ++s) {
            dj.run(s, w);
            for (int t = 0; t < n; ++t) {
                int a = dj.pred_arc()[t];
                if (t == s || a < 0) continue;
                bm.values[static_cast<size_t>(s) * m + a] =
                    std::max(0.0, detour[a] - inst.arcs[a].length + eps);
            }
        }
    } else if (rule == "flow" || rule == "rooted_flow") {
        // flow:        M_a  = max(0, F_a - l_a), F_a = disjoint-path bound on eta_a
        // rooted_flow: M_aw = max(0, min(F_a, B(w,v) - d_G(w,u)) - l_a), where B(w,v)
        //              bounds d_{G-I}(w,v) over all feasible I; 0 for w = v.
        const std::vector<double> fa = flow_arc_bounds(inst, deadline);
        if (rule == "flow") {
            for (int a = 0; a < m; ++a)
                if (inst.arcs[a].cost <= inst.budget)
                    per_arc[a] = std::max(0.0, fa[a] - inst.arcs[a].length + eps);
        } else {
            bm.root_dependent = true;
            bm.values.assign(static_cast<size_t>(n) * m, 0.0);
            auto dg = all_pairs(inst, removal_weights(inst, {}));
            std::vector<std::vector<double>> B(n);
            for (int w = 0; w < n; ++w) B[w] = distance_upper_bound_row(inst, w, deadline);
            for (int a = 0; a < m; ++a) {
                const Arc& e = inst.arcs[a];
                if (e.cost > inst.budget) continue;
                for (int w = 0; w < n; ++w) {
                    if (w == e.head) continue;
                    double bound = std::min(fa[a], B[w][e.head] - dg[w][e.tail]);
                    bm.values[static_cast<size_t>(w) * m + a] = std::max(0.0, bound - e.length + eps);
                }
            }
        }
    } else if (rule == "rooted_top" || rule == "rooted_path" || rule == "rooted_detour") {
        // Root-dependent values: M_aw = max(0, bound_aw - l_a), 0 if c_a > b, where
        //   rooted_detour: eta_aw = max over feasible I with a in I of
        //                  d_{G-I}(w,v) - d_{G-I}(w,u)                 (exact threshold)
        //   rooted_path:   min(lambda(u,v), lambda(w,v) - d_G(w,u))    (upper bound)
        //   rooted_top:    min(sigma(a), sigma(w,v) - d_G(w,u))        (upper bound)
        bm.root_dependent = true;
        bm.values.assign(static_cast<size_t>(n) * m, 0.0);
        std::vector<double> bound(static_cast<size_t>(n) * m, -INF);
        auto at = [&](int w, int a) -> double& { return bound[static_cast<size_t>(w) * m + a]; };
        if (rule == "rooted_detour") {
            std::vector<char> removed(m, 0);
            for_each_feasible_set(inst, deadline, [&](const std::vector<int>& set) {
                for (int a : set) removed[a] = 1;
                auto d = all_pairs(inst, removal_weights(inst, removed));
                for (int a : set) removed[a] = 0;
                for (int a : set) {
                    const int u = inst.arcs[a].tail, v = inst.arcs[a].head;
                    for (int w = 0; w < n; ++w) {
                        if (d[w][v] == INF || d[w][u] == INF)
                            throw std::invalid_argument("Assumption 2 violated: a feasible interdiction "
                                                        "disconnects the graph");
                        at(w, a) = std::max(at(w, a), d[w][v] - d[w][u]);
                    }
                }
            });
        } else {
            auto dg = all_pairs(inst, removal_weights(inst, {}));
            std::vector<std::vector<double>> lam;
            if (rule == "rooted_path") {
                GRBEnv env = quiet_env();
                lam.assign(n, std::vector<double>(n, 0.0));
                for (int s2 = 0; s2 < n; ++s2)
                    for (int t2 = 0; t2 < n; ++t2)
                        if (s2 != t2) lam[s2][t2] = longest_path_bound(inst, env, s2, t2, mip_time, deadline);
            }
            // sigma(a) and sigma(w,v) are computed once, not inside the (a, w) loop
            std::vector<double> sigma_arc;
            std::vector<std::vector<double>> sigma;
            if (rule == "rooted_top") {
                sigma_arc.resize(m);
                for (int a = 0; a < m; ++a) sigma_arc[a] = sigma_for(inst, inst.arcs[a].tail, inst.arcs[a].head, a);
                sigma.assign(n, std::vector<double>(n, 0.0));
                for (int w = 0; w < n; ++w)
                    for (int v = 0; v < n; ++v)
                        if (v != w) sigma[w][v] = sigma_for(inst, w, v, -1);
            }
            for (int a = 0; a < m; ++a) {
                const int u = inst.arcs[a].tail, v = inst.arcs[a].head;
                for (int w = 0; w < n; ++w) {
                    if (rule == "rooted_top")   // min(sigma(a), sigma(w,v) - d_G(w,u))
                        at(w, a) = w == v ? 0.0 : std::min(sigma_arc[a], sigma[w][v] - dg[w][u]);
                    else at(w, a) = std::min(std::max(lam[u][v], inst.arcs[a].length),
                                             (w == v ? 0.0 : lam[w][v]) - dg[w][u]);
                }
            }
        }
        for (int a = 0; a < m; ++a) {
            if (inst.arcs[a].cost > inst.budget) continue;   // never interdicted
            for (int w = 0; w < n; ++w)
                if (at(w, a) > -INF)
                    bm.values[static_cast<size_t>(w) * m + a] =
                        std::max(0.0, at(w, a) - inst.arcs[a].length + eps);
        }
    } else if (rule == "value") {
        std::fill(per_arc.begin(), per_arc.end(), value);
    } else {
        throw std::invalid_argument("unknown big-M rule '" + rule + "'");
    }

    if (!bm.root_dependent) bm.values = per_arc;
    bm.seconds = std::chrono::duration<double>(Clock::now() - t0).count();
    return bm;
}

}  // namespace apsp
