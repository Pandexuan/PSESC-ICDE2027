#include "Util.h"
#include "Node.h"

#include <vector>
#include <stack>
#include <iostream>
#include <cstdlib>

using namespace std;

double random_prob() {
    return static_cast<double>(rand()) / static_cast<double>(RAND_MAX);
}

void kosaraju(vector<vector<int> >& arr, int vertex_num, int edge_num, int* scc_ids) {
    // Placeholder only. Not used by PSESC.
    (void)arr;
    (void)edge_num;
    for (int i = 0; i < vertex_num; ++i) {
        scc_ids[i] = 0;
    }
}

BinHeap::BinHeap() : bh(NULL), offset(NULL), position(NULL) {}

BinHeap::~BinHeap() {
    delete[] offset;
    delete[] position;
}

void BinHeap::init(vector<Node> const& vec, int n) {
    // Placeholder only. Not used by PSESC.
    (void)vec;

    bhList.clear();
    for (int i = 0; i < n; ++i) {
        bhList.push_back(i);
    }

    if (offset) delete[] offset;
    if (position) delete[] position;

    offset = new int[n];
    position = new int[n];

    for (int i = 0; i < n; ++i) offset[i] = i;
    for (int i = 0; i < n; ++i) position[i] = i;
}

int BinHeap::pop() {
    // Placeholder: pop in FIFO order
    if (bhList.empty()) return -1;
    int x = bhList.front();
    bhList.erase(bhList.begin());
    return x;
}

void BinHeap::mod(int u, int bin, int n) {
    // Placeholder only. Not used by PSESC.
    (void)u;
    (void)bin;
    (void)n;
}

void BinHeap::printBinList() {
    cout << "BinHeap placeholder, size=" << bhList.size() << endl;
}