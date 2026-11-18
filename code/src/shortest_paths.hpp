// Shortest-path routines: Dijkstra with a binary heap, shortest-path-tree
// flows (the extreme points y of P_w used by the Benders cuts), and the
// "true" APSP value of an interdiction (interdicted arcs removed).
#pragma once

#include <limits>
#include <utility>
#include <vector>

#include "instance.hpp"

namespace apsp {

constexpr double INF = std::numeric_limits<double>::infinity();

// Sparse vector of (arc, coefficient).
using SparseFlow = std::vector<std::pair<int, double>>;

class Dijkstra {
public:
    explicit Dijkstra(const Instance& inst);

    // Shortest paths from source with arc weights w (w[a] = INF removes a).
    // Fills dist and pred_arc (-1 for the source and unreachable vertices).
    void run(int source, const std::vector<double>& w);
    // Distance source -> target (stops as soon as target is settled).
    double pair(int source, int target, const std::vector<double>& w);

    // Sum of the distances from the last source (INF if some vertex is unreachable).
    double total() const;
    // Number of tree paths using each arc of the last tree (the vector y_w).
    SparseFlow tree_flow(int source) const;

    const std::vector<double>& dist() const { return dist_; }
    const std::vector<int>& pred_arc() const { return pred_; }

private:
    const Instance& inst_;
    std::vector<double> dist_;
    std::vector<int> pred_;
    std::vector<char> done_;
    std::vector<std::pair<double, int>> heap_;
};

// Arc weights l_a + M_wa x_a of root w.
void penalized_weights(const Instance& inst, const double* big_m_row,
                       const std::vector<double>& x, std::vector<double>& w);

// Arc weights with the arcs in `removed` deleted.
std::vector<double> removal_weights(const Instance& inst, const std::vector<char>& removed);

// Sum of all n(n-1) distances after removing the arcs of `removed`.
double apsp_value(const Instance& inst, const std::vector<char>& removed);

// Distance s -> t after removing the arcs of `removed`.
double pair_distance(const Instance& inst, int s, int t, const std::vector<char>& removed);

}  // namespace apsp
