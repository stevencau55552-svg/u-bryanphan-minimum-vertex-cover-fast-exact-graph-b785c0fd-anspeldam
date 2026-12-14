# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stevencau55552-svg/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-anspeldam/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stevencau55552-svg/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-anspeldam/reward.svg)

Bounty: https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

Exact minimum vertex cover sizes for batches of undirected graphs (N <= 40), in pure Python 3.13 stdlib. Reads the sole file in `/input/`, writes answers to `/output/`.

Algorithm: per graph, bitmask adjacency; isolated/leaf reductions, connected-component split, bipartite graphs solved by König's theorem (Hopcroft-Karp maximum matching), and the remaining core by a maximum-independent-set branch-and-bound (MVC = N - alpha) with degree<=2 folding-free reductions and a greedy clique-cover bound on the complement side. Dense graphs use the complement maximum-clique colouring bound. Details evolve with measured rounds; see git history.
