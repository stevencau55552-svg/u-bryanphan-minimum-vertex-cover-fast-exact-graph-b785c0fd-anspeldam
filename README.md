# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stevencau55552-svg/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-anspeldam/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stevencau55552-svg/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-anspeldam/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Bounty: https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
(N <= 40, duplicate edges allowed), in pure Python 3.13 standard library.
The program reads the sole file in `/input/` and writes one integer per
graph to `/output/`, in input order.

## Algorithm

Per graph, adjacency is held as integer bitmasks (MVC = N - alpha, where
alpha is the maximum independent set size):

- Sparse graphs are split into connected components by bitmask BFS,
  which also 2-colours each component. Bipartite components are solved
  exactly by Koenig's theorem: a greedy maximal matching followed by
  augmenting-path (Kuhn) completion gives the maximum matching size.
  Denser graphs get an early-exit bipartiteness test when the edge
  count still allows a bipartite graph.
- Non-bipartite cores are kernelised first: degree <= 1 vertices are
  taken into the independent set, degree-2 vertices are taken (triangle
  case) or folded (merging their two neighbours), and universal
  vertices are dropped. This collapses paths, cycles, wheels and
  reducible planted structure before any search.
- The remaining core is solved by a Tomita MCS-style maximum-clique
  branch-and-bound on the complement graph, with bitsets throughout:
  greedy colouring of the complement (a clique cover of the original)
  bounds each branch, vertices expand in reverse colour order, and a
  greedy independent set seeds the bound. Vertices are relabelled
  before the search when it sharpens the colouring: by ascending
  degree for irregular graphs, and by complement degeneracy order for
  sparse near-regular graphs.
- Input parsing maps the byte tokens for vertex numbers (always
  0..39) through a small dict instead of calling `int()` per token,
  and adjacency is built with zipped token slices.
