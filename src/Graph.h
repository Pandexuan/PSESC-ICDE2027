#ifndef _GRAPH_H
#define _GRAPH_H

#include <vector>
#include <string>
#include <map>
#include <set>
#include <algorithm>
#include <queue>
#include <fstream>
#include <sstream>
#include <iostream>
#include <cmath>
#include <ctime>
#include <unordered_map>

#include "Node.h"
#include "Edge.h"
#include "Util.h"

using namespace std;

class Graph {
private:
    string filename;

    int vsize;                 // number of vertices
    long long edgenum;         // number of undirected edges

    vector<Node> nodes;        // vertices indexed by 0..vsize-1

    // Unified PSESC parameters
    double rho_val;            // significant-edge threshold: P*(u,v) >= rho
    double lambda_val;         // core-strength threshold: avg significant-edge probability >= lambda
    int    mu_val;             // minimum significant degree
    double tau_val;            // strong-edge threshold
    double gamma_val;          // dominance threshold for member vs hub

    // parameter strings for output naming
    string rho_s, lambda_s, mu_s, tau_s, gamma_s;

    // internal statistics
    long long denom_pairs;     // sum_i C(deg(i),2), kept for aligned reporting

    // PSESC core routines
    double computeSigConnectionProbExact(int u, int v_index);
    bool isSignificantEdgeOptimized(int u, int v_index, double threshold, double& decision_value);
    void buildSignificantGraph(vector<vector<int>>& sig_adj);
    void markCores(const vector<vector<int>>& sig_adj);
    void clusterCoresByBFS(const vector<vector<int>>& sig_adj);
    void absorbStrongPairs();
    void assignNonCoresAsMembersOrHubs(const vector<vector<int>>& sig_adj);

    // helpers
    int find_bi(const vector<Edge>& edges, int value) const;
    void union_subset(int u, int v);
    int  find_subset(int x);

    inline bool isStrongEdge(int u, int v) const {
        const double EPS = 1e-15;
        int j = find_bi(nodes[u].edges, v);
        if (j < 0) return false;
        return nodes[u].edges[j].prob + EPS >= tau_val;
    }

public:
    Graph();
    ~Graph();

    void readGraph(const string& filename);         // input format: u v p, undirected; auto-expand and symmetrize
    void printGraph(int printLevel = 1);

    void initializeGraph(string rho, string lambda, string mu, string tau, string gamma);
    void localCluster(string rho, string lambda, string mu, string tau, string gamma);

    // output
    void outputLocalResult();
    void saveProbability();

    // statistics
    void printNumberClusters();     // number of cores (type == 1)
    void summarizeCluster();        // print: clusters hubs outliers denom

    // AED
    double computeAED() const;

    // compatibility/debug hooks
    void testBinHeap();
    void printPre();
    void printClusterResult();
    void printClusterResultInFile();
    void printCore();
    void printSampledGraph();
};

#endif
