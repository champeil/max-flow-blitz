# Max-Flow Blitz — exact 64-network solver

![Max-Flow Blitz](docs/intro.png)

A reusable, exact maximum-flow solver in one Python file (standard
library only), built to the make.fun "Max-Flow Blitz: Fastest
64-Network Solver" brief
(`u-namduong-dev1809-max-flow-blitz-fastest-64-network-a6456bec`).
Built and verified locally for reuse; **not submitted to make.fun**
(the bounty charges a $1.75 entry fee, which was not paid).

## I/O contract

Networks back to back until EOF. Each network is a line `N M`
(2 ≤ N ≤ 400 nodes, 0 ≤ M ≤ 2000 edges in the brief) followed by M
lines `u v c`: a directed edge `u -> v` of integer capacity `c`
(0 to 1,000,000,000). The source is node 0, the sink is node N-1.
Output is one line per network: the exact maximum flow value
(answers can exceed 2^32; Python integers keep them exact).

Parallel edges add up; antiparallel edges, self-loops, zero
capacities, edges into the source and out of the sink are all
handled. In grading the program reads `/input/<id>.in` and writes
`/output/<id>.out` (`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`
override); with no input file present it reads stdin and writes
stdout, so it also works as a plain filter:

```sh
python3 main.py < networks.txt
```

## Algorithm

Exact in every branch; a measured dispatch only picks the faster
algorithm for the network's shape:

- **Push-relabel** (flat residual arrays, LIFO active stack, gap
  heuristic, exact initial heights from a reverse BFS) by default —
  fastest on grids, long paths, random and unit-capacity networks.
- **Bidirectional Dinic** when both the source fan-out and sink
  fan-in are at least 100 and capacities are not unit — planted-cut
  and star shapes, where augmenting paths are short and push-relabel
  wastes time returning excess. The level graph is built by
  alternating BFS layers from both ends (smaller frontier first)
  until the shortest augmenting-path length is pinned down, then a
  current-arc blocking-flow DFS runs on the admissible arcs.
- **Parallel-edge aggregation** first when edges-per-node is high
  (repeated-edge shapes): each unordered pair becomes one residual
  pair, shrinking the graph several-fold.

Residual arcs come in signed pairs (arc `ei^1` reverses arc `ei`), so
no separate reverse-index array is kept. Both solvers stop as soon as
the flow reaches min(source out-capacity, sink in-capacity), a bound
the answer often attains. Edges that can never carry s-t flow
(capacity 0, self-loops, into the source, out of the sink) are
dropped while parsing. Parsing is a single `map(int, data.split())`
pass; graph construction is fused with it.

## Verification (local, 2026-12-19)

- Public examples (ex1-small, ex2-edges, p1-practice): byte-identical
  to the kit reference outputs.
- `grade-local` (process driver, Python 3.12 shim for 3.13):
  score 100, 3/3 cases.
- Differential test vs an independent Edmonds-Karp reference:
  607 generated networks (tiny, disconnected, parallel/antiparallel
  heavy, huge capacities, unit bipartite, grids, planted-cut fans,
  general random) plus hand edge cases — 0 mismatches. After the
  optimization pass below, a further 260 networks (20 per shape
  family plus 60 fan shapes forcing the Dinic branch) match the
  previous solver's answers exactly, and grade-local still scores
  100, 3/3.
- Benchmark (this machine, CPU best-of, interleaved before/after):
  practice file (7 networks, parse + solve) 34.9 → 32.2 ms; a
  64-network mixed batch mimicking the hidden set's ten shape
  families 237 → 208 ms; per-family batches (6 networks each)
  improved 1.06–1.20×. The brief's cap is 2 s per 6–7-network test
  file. Parse + graph construction is roughly half the end-to-end
  time at these sizes, which is where most of the gain came from
  (signed residual pairs, slice-zip edge iteration, packed-integer
  aggregation, bound early exit); highest-label push-relabel,
  active-dict adjacency, iterative Dinic DFS and periodic global
  relabeling were all measured and rejected.

## Limits

Tuned for the brief's shapes (N ≤ 400, M ≤ 2000, integer
capacities). It is still exact outside them, but the dispatch
thresholds and the recursive Dinic DFS (recursion limit raised to
10000) assume modest path lengths; very large sparse networks would
want the push-relabel branch only. No min-cost flow, no
multi-commodity, no floating-point capacities.
