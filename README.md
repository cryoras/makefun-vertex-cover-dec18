[![make.fun live](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/cryoras/makefun-vertex-cover-dec18/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![Reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/cryoras/makefun-vertex-cover-dec18/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Entry by [cryoras](https://github.com/cryoras) (`makefun-vertex-cover-dec18`) for the make.fun bounty above.

`main.py` (Python standard library only) reads the batch file in
`$MAKEFUN_INPUT_DIR` (default `/input/<id>.in`): `T` graphs (1..64), each
`N M` (1..40 vertices) followed by `M` undirected edges, duplicates allowed.
It writes the exact minimum vertex cover size of each graph, one integer per
line, to `$MAKEFUN_OUTPUT_DIR/<id>.out` (default `/output/<id>.out`).

## Method

Adjacency is stored as Python `int` bitmasks. Each graph is split into
connected components, and each component is solved by the cheapest exact
route for its shape:

- **Bipartite component** — Koenig's theorem: optimum equals the size of a
  maximum matching (Hopcroft-Karp).
- **Very sparse component** (average degree <= 3.5) — branch-and-bound on the
  cover side with kernelization reductions (isolated vertex, degree-1 leaf
  takes its neighbour, degree-2 triangle takes the other two vertices), a
  maximal-matching lower bound, memoised states, a greedy upper bound, and
  branching "take v" vs "take all neighbours of v" on a maximum-degree
  vertex.
- **Denser component** — complement symmetry: cover size is
  `n - alpha(G) = n - omega(complement)`, solved by a bitset MaxClique
  branch-and-bound (BBMC greedy colour-sort bound). Vertices are relabelled
  by descending complement degree, or by a degeneracy ordering of the
  complement for near-regular graphs, which tightens the colour bound
  substantially.

No brute force over `2^N` subsets anywhere; the search trees on hard
40-vertex graphs are typically tens to a few hundred nodes.

## Verification

See `BUILD-REPORT.md` for fuzzing against a brute-force oracle, the public
examples, and benchmark numbers.
