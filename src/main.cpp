// main.cpp —— PSESC
#include <iostream>
#include <cstring>
#include <ctime>
#include <iomanip>
#include <cstdlib>

#include "Graph.h"

using namespace std;

void usage(const char* prog)
{
    cout << "Usage: [1]" << prog
         << " [2]file-name [3]rho [4]lambda [5]mu [6]tau [7]gamma [ [8]output ]\n";
}

int main(int argc, char *argv[])
{
    if (argc < 7) {
        usage(argv[0]);
        return 0;
    }

    srand((unsigned)time(NULL));

    Graph g;

    // Keep the same timing convention: do not count graph loading time
    clock_t end1, end;
    g.readGraph(argv[1]);
    end1 = clock();

    g.localCluster(argv[2], argv[3], argv[4], argv[5], argv[6]);
    end = clock();

    // Output format:
    // rho lambda mu tau gamma time cores clusters hubs outliers denom AED
    cout << argv[2] << " "   // rho
         << argv[3] << " "   // lambda
         << argv[4] << " "   // mu
         << argv[5] << " "   // tau
         << argv[6] << " ";  // gamma

    cout.setf(std::ios::fixed);
    cout << setprecision(3) << (double)(end - end1) / CLOCKS_PER_SEC << " ";

    g.printNumberClusters();  // cores
    g.summarizeCluster();     // clusters hubs outliers denom

    double aed = g.computeAED();
    cout << " " << setprecision(6) << aed;

    cout << endl;

    // optional output files
    if (argc >= 8 && strcmp(argv[7], "output") == 0) {
        g.outputLocalResult();
        g.saveProbability();
    }

    return 0;
}
