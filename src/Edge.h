#ifndef _EDGE_H
#define _EDGE_H

class Edge {
public:
    Edge(int end);
    Edge(int end, double prob);
    Edge();

    void setEdge(int end, double prob);
    bool compare(const int end) const;
    void resetEdge();

    int end;

    // Edge-level probability p(u,v)
    double prob;

    // Optional runtime/statistics fields
    double stat_time;
    int union_size_hint;

    // P*(u,v): significant connection probability
    double sig_prob;
    bool sig_prob_computed;

    // Legacy compatibility fields (currently unused in PSESC logic)
    int edge_exists;           // 0:not selected 1:exist -1:not exist
    int de_core_edge_count;    // unused
    bool de_core_similar;      // unused
};

class edge_finder {
public:
    explicit edge_finder(const int a) : end(a) {}

    bool operator()(const Edge& edge) const {
        return this->end == edge.end;
    }

private:
    int end;
};

#endif