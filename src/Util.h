#ifndef _UTIL_H
#define _UTIL_H

#include <cstdlib>
#include <vector>
#include <iostream>
#include <stack>

double random_prob();

// Legacy compatibility: Kosaraju SCC routine (unused in PSESC)
void kosaraju(std::vector<std::vector<int> >& arr, int vertex_num, int edge_num, int* scc_ids);

// Legacy compatibility: BinHeap structure (unused in PSESC)
class BinHeap {
private:
    std::vector<int>* bh;
    std::vector<int> bhList;
    int* offset;
    int* position;

public:
    BinHeap();
    ~BinHeap();

    void init(std::vector<class Node> const&, int);
    int pop();
    void mod(int u, int bin, int n);
    void printBinList();
};

#endif