#include "Graph.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;

namespace {
const double EPS = 1e-15;

double clampProbability(double value) {
    if (value < 0.0) return 0.0;
    if (value > 1.0) return 1.0;
    return value;
}
}

Graph::Graph() {
    vsize = 0;
    edgenum = 0;
    denom_pairs = 0;

    // Default parameter setting for PSESC
    rho_val = 0.2;
    lambda_val = 0.2;
    mu_val = 4;
    tau_val = 0.8;
    gamma_val = 0.5;
}

Graph::~Graph() {}

void Graph::readGraph(const string& file) {
    filename = file;

    ifstream fin(file.c_str());
    if (!fin) {
        cerr << "Fail to open " << file << endl;
        exit(1);
    }

    string line;
    int max_id = -1;

    {
        int u, v;
        double p;
        while (getline(fin, line)) {
            if (line.empty()) continue;
            istringstream ss(line);
            if (!(ss >> u >> v >> p)) continue;
            if (u > max_id) max_id = u;
            if (v > max_id) max_id = v;
        }
    }

    fin.clear();
    fin.seekg(0, ios::beg);

    vsize = max_id + 1;
    nodes.assign(vsize, Node());

    for (int i = 0; i < vsize; ++i) {
        nodes[i].pre = i;
        nodes[i].cid = i;
    }

    long long undirected_edges = 0;

    {
        int u, v;
        double p;
        while (getline(fin, line)) {
            if (line.empty()) continue;
            istringstream ss(line);
            if (!(ss >> u >> v >> p)) continue;
            if (u == v) continue; // ignore self-loop

            // add both directions
            nodes[u].edges.emplace_back(v, p);
            nodes[v].edges.emplace_back(u, p);

            nodes[u].deg_p += p;
            nodes[v].deg_p += p;

            ++undirected_edges;
        }
    }
    fin.close();

    // sort adjacency lists and deduplicate by keeping max probability
    for (int i = 0; i < vsize; ++i) {
        auto& E = nodes[i].edges;

        sort(E.begin(), E.end(),
             [](const Edge& a, const Edge& b) { return a.end < b.end; });

        vector<Edge> compacted;
        compacted.reserve(E.size());

        for (size_t k = 0; k < E.size();) {
            int id = E[k].end;
            double best = E[k].prob;

            size_t j = k + 1;
            while (j < E.size() && E[j].end == id) {
                best = max(best, E[j].prob);
                ++j;
            }

            compacted.emplace_back(id, best);
            k = j;
        }

        E.swap(compacted);
        nodes[i].degree = static_cast<int>(E.size()) + 1; // compatibility field
    }

    edgenum = undirected_edges;

    // denom_pairs = sum_i C(deg_i, 2), kept for aligned reporting
    denom_pairs = 0;
    for (int i = 0; i < vsize; ++i) {
        long long ki = static_cast<long long>(nodes[i].edges.size());
        denom_pairs += ki * (ki - 1) / 2LL;
    }
}

void Graph::printGraph(int printLevel) {
    if (printLevel > 0) {
        cout << "vsize:" << vsize << endl;
        cout << "number of edges:" << edgenum << endl;
    }

    if (printLevel > 2) {
        for (int i = 0; i < vsize; ++i) {
            cout << "node " << i
                 << " deg=" << nodes[i].edges.size()
                 << " deg_p=" << nodes[i].deg_p << endl;
        }
    }
}

void Graph::initializeGraph(string rho, string lambda, string mu, string tau, string gamma) {
    rho_s = rho;
    lambda_s = lambda;
    mu_s = mu;
    tau_s = tau;
    gamma_s = gamma;

    rho_val = atof(rho.c_str());
    if (!(rho_val > 0.0 && rho_val <= 1.0)) rho_val = 0.2;

    lambda_val = atof(lambda.c_str());
    if (!(lambda_val > 0.0 && lambda_val <= 1.0)) lambda_val = 0.2;

    mu_val = atoi(mu.c_str());
    if (mu_val < 1) mu_val = 4;

    tau_val = atof(tau.c_str());
    if (!(tau_val > 0.0 && tau_val <= 1.0)) tau_val = 0.8;

    gamma_val = atof(gamma.c_str());
    if (!(gamma_val > 0.0 && gamma_val < 1.0)) gamma_val = 0.5;

    // reset node/edge states
    for (int u = 0; u < vsize; ++u) {
        nodes[u].hasnt_been_visited = true;
        nodes[u].is_clustered = false;
        nodes[u].is_core = false;
        nodes[u].type = 0;
        nodes[u].pre = u;
        nodes[u].cid = u;

        for (auto& e : nodes[u].edges) {
            e.sig_prob = 0.0;
            e.sig_prob_computed = false;
            e.stat_time = 0.0;
            e.union_size_hint = 0;
        }
    }
}

// P*(u,v) = 1 - (1 - p_uv) * Π_w (1 - p_uw * p_vw)
double Graph::computeSigConnectionProbExact(int u, int v_index) {
    const int v = nodes[u].edges[v_index].end;
    const double p_uv = nodes[u].edges[v_index].prob;

    const auto& Eu = nodes[u].edges;
    const auto& Ev = nodes[v].edges;

    size_t i = 0, j = 0;
    double log_prod = 0.0;

    while (i < Eu.size() && j < Ev.size()) {
        int a = Eu[i].end;
        int b = Ev[j].end;

        if (a == v) {
            ++i;
            continue;
        }
        if (b == u) {
            ++j;
            continue;
        }

        if (a == b) {
            double q = Eu[i].prob * Ev[j].prob;
            double term = 1.0 - q;
            if (term < EPS) term = EPS;
            log_prod += log(term);
            ++i;
            ++j;
        } else if (a < b) {
            ++i;
        } else {
            ++j;
        }
    }

    double prod = clampProbability(exp(log_prod));

    double p_star = 1.0 - (1.0 - p_uv) * prod;
    return p_star;
}

bool Graph::isSignificantEdgeOptimized(int u, int v_index, double threshold, double& decision_value) {
    const int v = nodes[u].edges[v_index].end;
    const double p_uv = nodes[u].edges[v_index].prob;

    decision_value = p_uv;
    if (p_uv + EPS >= threshold) {
        return true;
    }

    const auto& Eu = nodes[u].edges;
    const auto& Ev = nodes[v].edges;

    size_t i = 0, j = 0;
    double log_prod = 0.0;

    while (i < Eu.size() && j < Ev.size()) {
        int a = Eu[i].end;
        int b = Ev[j].end;

        if (a == v) {
            ++i;
            continue;
        }
        if (b == u) {
            ++j;
            continue;
        }

        if (a == b) {
            double q = Eu[i].prob * Ev[j].prob;
            double term = 1.0 - q;
            if (term < EPS) term = EPS;
            log_prod += log(term);

            double prod = clampProbability(exp(log_prod));
            double partial_lb = 1.0 - (1.0 - p_uv) * prod;
            decision_value = partial_lb;
            if (partial_lb + EPS >= threshold) {
                return true;
            }

            ++i;
            ++j;
        } else if (a < b) {
            ++i;
        } else {
            ++j;
        }
    }

    double prod = clampProbability(exp(log_prod));
    double p_star = 1.0 - (1.0 - p_uv) * prod;
    decision_value = p_star;
    return p_star + EPS >= threshold;
}

// Build significant-edge graph: keep edges with P*(u,v) >= rho
void Graph::buildSignificantGraph(vector<vector<int>>& sig_adj) {
    sig_adj.assign(vsize, {});
    const double threshold = rho_val;

    for (int u = 0; u < vsize; ++u) {
        auto& E = nodes[u].edges;

        for (int i = 0; i < static_cast<int>(E.size()); ++i) {
            int v = E[i].end;
            if (u < v) {
                double decision_value = 0.0;
                bool is_significant = isSignificantEdgeOptimized(u, i, threshold, decision_value);

                nodes[u].edges[i].sig_prob = decision_value;
                nodes[u].edges[i].sig_prob_computed = true;

                int j = find_bi(nodes[v].edges, u);
                if (j >= 0) {
                    nodes[v].edges[j].sig_prob = decision_value;
                    nodes[v].edges[j].sig_prob_computed = true;
                }

                if (is_significant) {
                    sig_adj[u].push_back(v);
                    sig_adj[v].push_back(u);
                }
            }
        }
    }
}

// Core condition: significant degree >= mu, and average edge probability >= lambda
void Graph::markCores(const vector<vector<int>>& sig_adj) {
    for (int u = 0; u < vsize; ++u) {
        int deg_sig = static_cast<int>(sig_adj[u].size());
        double sum_p = 0.0;

        for (int v : sig_adj[u]) {
            int j = find_bi(nodes[u].edges, v);
            if (j >= 0) sum_p += nodes[u].edges[j].prob;
        }

        double avg_p = (deg_sig > 0) ? (sum_p / deg_sig) : 0.0;

        if (deg_sig >= mu_val && avg_p + EPS >= lambda_val) {
            nodes[u].is_core = true;
            nodes[u].type = 1;
        } else {
            nodes[u].is_core = false;
            if (nodes[u].type == 1) nodes[u].type = 0;
        }
    }
}

// BFS over core-core significant edges
void Graph::clusterCoresByBFS(const vector<vector<int>>& sig_adj) {
    vector<char> vis(vsize, 0);

    for (int u = 0; u < vsize; ++u) {
        if (nodes[u].is_core && !vis[u]) {
            queue<int> q;
            q.push(u);
            vis[u] = 1;

            nodes[u].is_clustered = true;
            nodes[u].cid = u;

            while (!q.empty()) {
                int x = q.front();
                q.pop();

                for (int y : sig_adj[x]) {
                    if (!nodes[y].is_core) continue;

                    if (!vis[y]) {
                        vis[y] = 1;
                        nodes[y].is_clustered = true;
                        nodes[y].cid = u;
                        union_subset(y, u); // attach y to root u
                        q.push(y);
                    }
                }
            }
        }
    }
}

// For each non-core and unclustered node u:
// 1) accumulate support from significant edges and strong edges to existing clusters
// 2) if no support -> outlier
// 3) if exactly one cluster -> member
// 4) if multiple clusters:
//      maxW > gamma * sumW -> member of argmax cluster
//      otherwise -> hub
void Graph::assignNonCoresAsMembersOrHubs(const vector<vector<int>>& sig_adj) {
    for (int u = 0; u < vsize; ++u) {
        if (nodes[u].is_core) continue;
        if (nodes[u].is_clustered) continue;

        unordered_map<int, double> W;
        W.reserve(8);

        auto add_support = [&](int v, double w) {
            if (!nodes[v].is_clustered) return;
            int cid = nodes[v].cid;
            W[cid] += w;
        };

        // support from significant edges
        for (int v : sig_adj[u]) {
            int j = find_bi(nodes[u].edges, v);
            if (j >= 0) add_support(v, nodes[u].edges[j].prob);
        }

        // support from strong edges
        for (const auto& e : nodes[u].edges) {
            if (e.prob + EPS >= tau_val) {
                add_support(e.end, e.prob);
            }
        }

        if (W.empty()) {
            nodes[u].type = 4; // outlier
            nodes[u].is_clustered = false;
            nodes[u].cid = u;
            continue;
        }

        if (W.size() == 1) {
            int cid = W.begin()->first;
            nodes[u].type = 2; // member
            nodes[u].is_clustered = true;
            nodes[u].cid = cid;
            union_subset(u, cid);
            continue;
        }

        double sumW = 0.0;
        double maxW = -1.0;
        int best = -1;

        for (auto& kv : W) {
            sumW += kv.second;
            if (kv.second > maxW) {
                maxW = kv.second;
                best = kv.first;
            }
        }

        if (maxW > gamma_val * sumW) {
            nodes[u].type = 2; // member
            nodes[u].is_clustered = true;
            nodes[u].cid = best;
            union_subset(u, best);
        } else {
            nodes[u].type = 3; // hub
            nodes[u].is_clustered = false;
            nodes[u].cid = u;
        }
    }
}

// On residual non-core and unclustered vertices, cluster connected components
// in the strong-edge subgraph if component size >= 2
void Graph::absorbStrongPairs() {
    vector<vector<int>> strong_adj(vsize);

    for (int u = 0; u < vsize; ++u) {
        if (nodes[u].is_core || nodes[u].is_clustered) continue;

        for (const auto& e : nodes[u].edges) {
            int v = e.end;
            if (u >= v) continue;
            if (nodes[v].is_core || nodes[v].is_clustered) continue;

            if (e.prob + EPS >= tau_val) {
                strong_adj[u].push_back(v);
                strong_adj[v].push_back(u);
            }
        }
    }

    vector<char> vis(vsize, 0);

    for (int u = 0; u < vsize; ++u) {
        if (nodes[u].is_core || nodes[u].is_clustered) continue;
        if (vis[u]) continue;
        if (strong_adj[u].empty()) continue;

        queue<int> q;
        vector<int> comp;

        q.push(u);
        vis[u] = 1;
        comp.push_back(u);

        while (!q.empty()) {
            int x = q.front();
            q.pop();

            for (int v : strong_adj[x]) {
                if (vis[v]) continue;
                vis[v] = 1;
                comp.push_back(v);
                q.push(v);
            }
        }

        if (comp.size() >= 2) {
            int root = comp[0];
            for (int v : comp) {
                nodes[v].is_clustered = true;
                nodes[v].type = 2; // non-core member
                nodes[v].cid = root;
                union_subset(v, root);
            }
        }
    }
}

void Graph::localCluster(string rho, string lambda, string mu, string tau, string gamma) {
    initializeGraph(rho, lambda, mu, tau, gamma);

    vector<vector<int>> sig_adj;
    buildSignificantGraph(sig_adj);
    markCores(sig_adj);
    clusterCoresByBFS(sig_adj);

    // first assign residual nodes using significant-edge and strong-edge evidence
    assignNonCoresAsMembersOrHubs(sig_adj);

    // then cluster remaining residual nodes by strong-edge connected components
    absorbStrongPairs();
}

void Graph::outputLocalResult() {
    ofstream fout((filename + "-" + rho_s + "-" + lambda_s + "-" + mu_s + "-" +
                   tau_s + "-" + gamma_s + ".cluster_psesc").c_str());

    map<int, vector<int>> bucket;
    for (int i = 0; i < vsize; ++i) {
        if (nodes[i].is_clustered) {
            bucket[nodes[i].cid].push_back(i);
        }
    }

    for (auto& kv : bucket) {
        for (int u : kv.second) {
            if (nodes[u].type == 1) fout << u << "_c ";
            else if (nodes[u].type == 2) fout << u << "_n ";
        }
        fout << "\n";
    }

    for (int i = 0; i < vsize; ++i) {
        if (nodes[i].type == 3) fout << i << "_h\n";
        else if (nodes[i].type == 4) fout << i << "_o\n";
    }
}

void Graph::saveProbability() {
    ofstream fout((filename + "-" + rho_s + "-" + lambda_s + "-" + mu_s + "-" +
                   tau_s + "-" + gamma_s + ".prob_psesc").c_str());

    for (int u = 0; u < vsize; ++u) {
        for (size_t i = 0; i < nodes[u].edges.size(); ++i) {
            int v = nodes[u].edges[i].end;
            if (u < v) {
                double p = nodes[u].edges[i].prob;
                double exact_p_star = computeSigConnectionProbExact(u, static_cast<int>(i));
                fout << u << " " << v << " " << p << " " << exact_p_star << "\n";
            }
        }
    }
}

void Graph::printNumberClusters() {
    int cores = 0;
    for (int i = 0; i < vsize; ++i) {
        if (nodes[i].type == 1) ++cores;
    }
    cout << cores << " ";
}

void Graph::summarizeCluster() {
    set<int> cluster_ids;
    int hubs = 0;
    int outs = 0;

    for (int i = 0; i < vsize; ++i) {
        if (nodes[i].is_clustered) cluster_ids.insert(nodes[i].cid);
        if (nodes[i].type == 3) ++hubs;
        else if (nodes[i].type == 4) ++outs;
    }

    cout << static_cast<int>(cluster_ids.size()) << " " << hubs << " " << outs << " " << denom_pairs;
}

// Only clustered nodes are considered. Hubs and outliers are excluded.
// For each cluster i:
//   val_i = 2 * (sum of intra-cluster edge probabilities) / (|V_i| * (|V_i|-1))
// AED = average of val_i over all clusters with |V_i| >= 2
double Graph::computeAED() const {
    unordered_map<int, int> sizeK;
    sizeK.reserve(vsize * 0.5 + 16);

    for (int u = 0; u < vsize; ++u) {
        if (nodes[u].is_clustered) {
            sizeK[nodes[u].cid] += 1;
        }
    }

    if (sizeK.empty()) return 0.0;

    unordered_map<int, double> sumProb;
    sumProb.reserve(sizeK.size() * 2 + 16);

    for (int u = 0; u < vsize; ++u) {
        if (!nodes[u].is_clustered) continue;
        int cu = nodes[u].cid;

        for (size_t i = 0; i < nodes[u].edges.size(); ++i) {
            int v = nodes[u].edges[i].end;
            if (u >= v) continue;
            if (!nodes[v].is_clustered) continue;

            int cv = nodes[v].cid;
            if (cu == cv) {
                sumProb[cu] += nodes[u].edges[i].prob;
            }
        }
    }

    double aed_sum = 0.0;
    int cnt = 0;

    for (const auto& kv : sizeK) {
        int cid = kv.first;
        int sz = kv.second;

        if (sz >= 2) {
            double denom = static_cast<double>(sz) * static_cast<double>(sz - 1);
            double numer = 2.0 * (sumProb.count(cid) ? sumProb.at(cid) : 0.0);
            double val = (denom > 0.0) ? (numer / denom) : 0.0;
            aed_sum += val;
            ++cnt;
        }
    }

    if (cnt == 0) return 0.0;
    return aed_sum / static_cast<double>(cnt);
}

int Graph::find_bi(const vector<Edge>& edges, int value) const {
    int l = 0;
    int r = static_cast<int>(edges.size()) - 1;

    while (l <= r) {
        int m = (l + r) >> 1;
        if (edges[m].end == value) return m;
        if (edges[m].end < value) l = m + 1;
        else r = m - 1;
    }
    return -1;
}

// Attach the set containing u to the set containing v
void Graph::union_subset(int u, int v) {
    int fu = find_subset(u);
    int fv = find_subset(v);
    if (fu != fv) nodes[fu].pre = fv;
}

int Graph::find_subset(int x) {
    int r = x;
    while (nodes[r].pre != r) r = nodes[r].pre;

    int i = x, j;
    while (i != r) {
        j = nodes[i].pre;
        nodes[i].pre = r;
        i = j;
    }
    return r;
}

void Graph::testBinHeap() {}
void Graph::printPre() {}
void Graph::printClusterResult() {}
void Graph::printClusterResultInFile() {}
void Graph::printCore() {}
void Graph::printSampledGraph() {}
