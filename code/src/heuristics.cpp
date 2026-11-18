#include "heuristics.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <stdexcept>

#include "shortest_paths.hpp"

namespace apsp {

std::vector<double> edge_betweenness(const Instance& inst) {
    const int n = inst.n, m = inst.m();
    std::vector<double> score(m, 0.0), sigma(n), delta(n), dist(n);
    std::vector<std::vector<int>> pred(n);    // arcs on shortest paths into v
    std::vector<int> order;
    using Item = std::pair<double, int>;
    for (int s = 0; s < n; ++s) {
        std::fill(sigma.begin(), sigma.end(), 0.0);
        std::fill(delta.begin(), delta.end(), 0.0);
        std::fill(dist.begin(), dist.end(), INF);
        for (auto& p : pred) p.clear();
        order.clear();
        std::vector<char> done(n, 0);
        std::vector<Item> heap{{0.0, s}};
        dist[s] = 0.0;
        sigma[s] = 1.0;
        while (!heap.empty()) {
            std::pop_heap(heap.begin(), heap.end(), std::greater<Item>());
            auto [d, u] = heap.back();
            heap.pop_back();
            if (done[u]) continue;
            done[u] = 1;
            order.push_back(u);
            for (int a : inst.out[u]) {
                int v = inst.arcs[a].head;
                double nd = d + inst.arcs[a].length;
                if (nd < dist[v] - 1e-9) {
                    dist[v] = nd;
                    sigma[v] = sigma[u];
                    pred[v] = {a};
                    heap.push_back({nd, v});
                    std::push_heap(heap.begin(), heap.end(), std::greater<Item>());
                } else if (std::fabs(nd - dist[v]) <= 1e-9 && !done[v]) {
                    sigma[v] += sigma[u];
                    pred[v].push_back(a);
                }
            }
        }
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            int w = *it;
            for (int a : pred[w]) {
                int v = inst.arcs[a].tail;
                double c = sigma[v] / sigma[w] * (1.0 + delta[w]);
                score[a] += c;
                delta[v] += c;
            }
        }
    }
    return score;
}

std::vector<int> betweenness_heuristic(const Instance& inst) {
    std::vector<double> score = edge_betweenness(inst);
    std::vector<int> order(inst.m());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
        return score[a] / inst.arcs[a].cost > score[b] / inst.arcs[b].cost;
    });
    std::vector<int> chosen;
    std::vector<char> removed(inst.m(), 0);
    int residual = inst.budget;
    for (int a : order) {
        if (inst.arcs[a].cost > residual) continue;
        removed[a] = 1;
        if (!strongly_connected(inst, removed)) { removed[a] = 0; continue; }
        chosen.push_back(a);
        residual -= inst.arcs[a].cost;
    }
    return chosen;
}

std::vector<int> greedy_heuristic(const Instance& inst) {
    std::vector<int> chosen;
    std::vector<char> removed(inst.m(), 0);
    int residual = inst.budget;
    double current = apsp_value(inst, removed);
    while (true) {
        int best_arc = -1;
        double best_value = current;
        for (int a = 0; a < inst.m(); ++a) {
            if (removed[a] || inst.arcs[a].cost > residual) continue;
            removed[a] = 1;
            double v = apsp_value(inst, removed);
            removed[a] = 0;
            if (v != INF && v > best_value) { best_value = v; best_arc = a; }
        }
        if (best_arc < 0) return chosen;
        removed[best_arc] = 1;
        chosen.push_back(best_arc);
        residual -= inst.arcs[best_arc].cost;
        current = best_value;
    }
}

std::vector<int> run_heuristic(const Instance& inst, const std::string& name) {
    if (name == "betweenness") return betweenness_heuristic(inst);
    if (name == "greedy") return greedy_heuristic(inst);
    throw std::invalid_argument("unknown heuristic '" + name + "'");
}

}  // namespace apsp
