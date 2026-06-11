#include "Node.h"

Node::Node() {
    hasnt_been_visited = true;
    is_core = false;
    is_clustered = false;
    type = 0;

    // legacy compatibility fields
    is_global_core = false;
    is_deterministic_core = false;
    count_deterministic_core = 0;
    sdegree = 1;
    de_core_neighbors = 1;

    // graph / clustering fields
    degree = 1;   // compatibility: typically edges.size() + 1
    sd = 0;       // unused
    ed = 1;       // unused

    pre = 0;      // disjoint-set parent
    cid = 0;      // cluster id

    deg_p = 0.0;  // probabilistic degree: sum_v p(u,v)
}

Node::~Node() {}

void Node::clearNode() {
    edges.clear();
    deg_p = 0.0;
}