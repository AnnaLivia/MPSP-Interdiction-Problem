#include "shortest_paths.hpp"

#include <algorithm>
#include <functional>
#include <numeric>

namespace apsp {

Dijkstra::Dijkstra(const Instance& inst)
    : inst_(inst), dist_(inst.n), pred_(inst.n), done_(inst.n) {
    heap_.reserve(inst.m() + inst.n);
}

void Dijkstra::run(int source, const std::vector<double>& w) {
    std::fill(dist_.begin(), dist_.end(), INF);
    std::fill(pred_.begin(), pred_.end(), -1);
    std::fill(done_.begin(), done_.end(), 0);
    heap_.clear();
    auto cmp = std::greater<std::pair<double, int>>();
    dist_[source] = 0.0;
    heap_.push_back({0.0, source});
    while (!heap_.empty()) {
        std::pop_heap(heap_.begin(), heap_.end(), cmp);
        auto [d, u] = heap_.back();
        heap_.pop_back();
        if (done_[u]) continue;
        done_[u] = 1;
        for (int a : inst_.out[u]) {
            if (w[a] == INF) continue;
            int v = inst_.arcs[a].head;
            double nd = d + w[a];
            if (nd < dist_[v]) {
                dist_[v] = nd;
                pred_[v] = a;
                heap_.push_back({nd, v});
                std::push_heap(heap_.begin(), heap_.end(), cmp);
            }
        }
    }
}

double Dijkstra::pair(int source, int target, const std::vector<double>& w) {
    std::fill(dist_.begin(), dist_.end(), INF);
    std::fill(done_.begin(), done_.end(), 0);
    heap_.clear();
    auto cmp = std::greater<std::pair<double, int>>();
    dist_[source] = 0.0;
    heap_.push_back({0.0, source});
    while (!heap_.empty()) {
        std::pop_heap(heap_.begin(), heap_.end(), cmp);
        auto [d, u] = heap_.back();
        heap_.pop_back();
        if (done_[u]) continue;
        if (u == target) return d;
        done_[u] = 1;
        for (int a : inst_.out[u]) {
            if (w[a] == INF) continue;
            int v = inst_.arcs[a].head;
            double nd = d + w[a];
            if (nd < dist_[v]) {
                dist_[v] = nd;
                heap_.push_back({nd, v});
                std::push_heap(heap_.begin(), heap_.end(), cmp);
            }
        }
    }
    return INF;
}

double Dijkstra::total() const {
    double s = 0.0;
    for (double d : dist_) {
        if (d == INF) return INF;
        s += d;
    }
    return s;
}

SparseFlow Dijkstra::tree_flow(int source) const {
    // Subtree sizes, processing vertices by decreasing distance (children
    // are strictly farther than their parent because lengths are positive).
    std::vector<int> order(inst_.n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return dist_[a] > dist_[b]; });
    std::vector<double> subtree(inst_.n, 1.0);
    SparseFlow y;
    y.reserve(inst_.n - 1);
    for (int t : order) {
        if (t == source || pred_[t] < 0) continue;
        int a = pred_[t];
        y.push_back({a, subtree[t]});
        subtree[inst_.arcs[a].tail] += subtree[t];
    }
    std::sort(y.begin(), y.end());
    return y;
}

void penalized_weights(const Instance& inst, const double* big_m_row,
                       const std::vector<double>& x, std::vector<double>& w) {
    w.resize(inst.m());
    for (int a = 0; a < inst.m(); ++a) w[a] = inst.arcs[a].length + big_m_row[a] * x[a];
}

std::vector<double> removal_weights(const Instance& inst, const std::vector<char>& removed) {
    std::vector<double> w(inst.m());
    for (int a = 0; a < inst.m(); ++a)
        w[a] = (!removed.empty() && removed[a]) ? INF : inst.arcs[a].length;
    return w;
}

double apsp_value(const Instance& inst, const std::vector<char>& removed) {
    std::vector<double> w = removal_weights(inst, removed);
    Dijkstra dj(inst);
    double total = 0.0;
    for (int s = 0; s < inst.n; ++s) {
        dj.run(s, w);
        double t = dj.total();
        if (t == INF) return INF;
        total += t;
    }
    return total;
}

double pair_distance(const Instance& inst, int s, int t, const std::vector<char>& removed) {
    Dijkstra dj(inst);
    return dj.pair(s, t, removal_weights(inst, removed));
}

}  // namespace apsp
