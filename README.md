# PSESC-ICDE2027

Reference implementation of PSESC for structural clustering on probabilistic graphs.

## Input Format

Each line contains one undirected probabilistic edge:

```text
u v p
```

`u` and `v` are 0-based consecutive vertex IDs, and `p in (0,1]`.
Each undirected edge only needs to appear once; the program stores both directions automatically.

## Build

```sh
make
```

## Run

```sh
./psesc graph.txt rho lambda mu tau gamma
./psesc graph.txt rho lambda mu tau gamma output
```

Parameters:

- `rho`: significant-edge threshold
- `lambda`: core-strength threshold
- `mu`: minimum significant degree
- `tau`: strong-edge threshold
- `gamma`: dominance threshold

Stdout fields:

```text
rho lambda mu tau gamma time cores clusters hubs outliers denom AED
```

When the optional `output` argument is provided, the program writes:

- `*.cluster_psesc`
- `*.prob_psesc`

Cluster output keeps the original labels: `id_c`, `id_n`, `id_h`, and `id_o`.

This version implements decision-preserving direct acceptance and early termination.
These optimizations only reduce the average scanning cost of significant-edge tests and do not change the binary significant-edge decisions.

`saveProbability()` outputs exact `P*(u,v)` values. It recomputes the full probability for each edge before writing diagnostic output, so early-termination lower bounds are never reported as exact probabilities.
