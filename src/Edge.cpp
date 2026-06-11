#include "Edge.h"

Edge::Edge(int end) {
    this->end = end;
    this->prob = 1.0;
    this->sig_prob = 0.0;
    this->sig_prob_computed = false;
    this->edge_exists = 0;
    this->de_core_edge_count = 0;
    this->de_core_similar = false;
    this->stat_time = 0.0;
    this->union_size_hint = 0;
}

Edge::Edge(int end, double prob) {
    this->end = end;
    this->prob = prob;
    this->sig_prob = 0.0;
    this->sig_prob_computed = false;
    this->edge_exists = 0;
    this->de_core_edge_count = 0;
    this->de_core_similar = false;
    this->stat_time = 0.0;
    this->union_size_hint = 0;
}

Edge::Edge() {
    this->end = -1;
    this->prob = 1.0;
    this->sig_prob = 0.0;
    this->sig_prob_computed = false;
    this->edge_exists = 0;
    this->de_core_edge_count = 0;
    this->de_core_similar = false;
    this->stat_time = 0.0;
    this->union_size_hint = 0;
}

bool Edge::compare(const int end) const {
    return this->end == end;
}

void Edge::setEdge(int end, double prob) {
    this->end = end;
    this->prob = prob;
}

void Edge::resetEdge() {
    sig_prob = 0.0;
    sig_prob_computed = false;
    edge_exists = 0;
}