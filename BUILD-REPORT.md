# Build report: vertex-cover-dec18

Bounty: `u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`
(Minimum Vertex Cover: Fast Exact Graph Kernel), deadline 18 Dec 2026
01:00 UTC / 08:00 WIB. Spec from kit `competition.yaml` / `RULES.txt`:
`main.py`, Python 3.13 stdlib only, reads `/input/<id>.in`, writes
`/output/<id>.out`, T 1..64, N 1..40, duplicate edges possible, time cap
1.9 s per hidden/practice test and 1 s per other public example. The entry
also honours `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`.

## Solver

Per connected component: bipartite -> Hopcroft-Karp maximum matching
(Koenig); average degree <= 3.5 -> cover-side branch-and-bound with
kernelization reductions (isolated, degree-1 leaf, degree-2 triangle),
maximal-matching lower bound, memoisation, greedy upper bound, branching
take-v vs take-N(v); otherwise complement MaxClique bitset branch-and-bound
(BBMC colour-sort bound) with descending-complement-degree relabelling, or
degeneracy ordering for near-regular graphs. Dispatch threshold and
orderings were chosen from measured node counts and timings, not guessed:
e.g. complement-degree relabelling cut BBMC nodes on G(40,0.12) from 710 to
140 per 12 graphs, and degeneracy ordering cut nodes on random 5-regular
graphs from 1146 to 749 per 8 graphs.

## Correctness (all run locally, final code)

- Exhaustive: every graph on n <= 6 vertices (33,867 graphs) matches a
  brute-force oracle.
- Random fuzz: 500 graphs, n 1..16, p in {0, .05, .15, .3, .5, .75, .95, 1},
  all three methods (dispatch, branch-and-bound, MaxClique) match brute
  force. An earlier 800-graph fuzz of the same methods also passed.
- Structured cases (empty, single edge, C5, C6, star, K8, K3,6, path)
  match brute force.
- Cross-method agreement at N=40: branch-and-bound and MaxClique answers
  agree on every benchmark graph below (random, regular, circulant,
  complete multipartite, Petersen blow-up, planted independent set).
- Public examples end-to-end via env dirs, `python3 -P -s main.py`:
  ex1-brief, ex2-edges, p1-practice all byte-match the reference outputs.

## Benchmarks (honest numbers)

Measured in-process on the shared build VM (1.5 shared CPUs, other swarm
workers running, so wall times are inflated and noisy; min-of-repeats
reported). Grader hardware should be faster and uncontended.

Public examples (solve only, min of 7): ex2-edges (T=64) 4.1 ms;
p1-practice (T=38, N=40, M=60..260) 77-116 ms across runs.

Worst-case-style batches, T=64 graphs of N=40 (min of 3): random 3-regular
510 ms, 4-regular 477 ms, 5-regular 315 ms, G(40,0.12) 148 ms. All well
under the 1.9 s cap even on this contended VM; regular graphs are the
hardest family found.

Per-family comparison (min of 3, earlier build with the same core methods):
BBMC beat cover-side branch-and-bound on almost every family except very
sparse random graphs (G(40,0.06..0.08)), which is why the dispatch
threshold sits at average degree 3.5. Examples: G(40,0.25) x16 BBMC 30 ms
vs B&B 296 ms; 8-regular x12 BBMC 24 ms vs B&B 214 ms; K5x8 x4 BBMC
0.4 ms; Petersen blow-up x4 BBMC 2.6 ms; planted independent set x12
BBMC 9.4 ms.

## Risks / notes

- No credentials, no network, no GitHub/push/submit performed; local commit
  only, per instructions.
- Remaining risk is a hidden family harder than random regular graphs at
  N=40 (e.g. crafted Ramsey-type graphs); the two independent exact
  methods plus bipartite/component decomposition cover the known hard
  families, and the measured margin to the 1.9 s cap is roughly 4x on a
  contended VM.
