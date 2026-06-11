#ifndef _NODE_H
#define _NODE_H

#include <vector>
#include "Edge.h"

class Node {
public:
    // adjacency list, sorted by edge.end after graph loading
    std::vector<Edge> edges;

    // graph / clustering fields
    int degree;   // compatibility field: usually edges.size() + 1
    int sd;       // unused compatibility field
    int ed;       // unused compatibility field
    int pre;      // disjoint-set parent
    int cid;      // cluster id

    bool hasnt_been_visited;
    bool is_core;
    bool is_clustered;

    // 0: undetermined, 1: core, 2: member, 3: hub, 4: outlier
    int type;

    // legacy compatibility fields (currently unused in PSESC)
    int sdegree;
    bool is_global_core;
    bool is_deterministic_core;
    int count_deterministic_core;
    int de_core_neighbors;

    // probabilistic degree: sum of incident edge probabilities
    double deg_p;

    Node();
    ~Node();

    void clearNode();
};

#endif