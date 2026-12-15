# Koenig bipartite + leaf-kernel + complement MCQ colouring-bound exact vertex cover — 3,009 brute-force-verified graphs, 38-graph practice batch solved in 37 ms

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/khyogs13-crypto/mf-vertex-cover-1215/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/khyogs13-crypto/mf-vertex-cover-1215/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only, no
network). Least CPU wins, so every stage is chosen to keep the hard search
away from graphs that have a cheaper exact route.

## Technique

Each graph is split into connected components (isolated vertices never
join a cover), and each component takes the cheapest exact path:

- **Bipartite components** are solved by Koenig's theorem — minimum cover
  equals maximum matching — with a greedy-seeded augmenting-path matching
  (Kuhn's algorithm) run from the smaller side. A Mantel edge-count check
  skips the bipartiteness test entirely on graphs too dense to be
  bipartite, so dense batches pay nothing for it.
- **Leaf kernelisation** removes degree-one vertices before searching: a
  leaf belongs to some maximum independent set, so it is taken and deleted
  with its neighbour, repeatedly, until only the hard core remains. This
  collapses trees, paths, stars and reducible planted graphs.
- **The core** is searched as a maximum clique in the complement graph
  (minimum cover = vertices outside a maximum independent set) with
  Tomita's MCQ branch and bound. Candidates are greedily coloured in the
  complement — each colour class is a clique of the original graph and
  holds at most one independent-set vertex — and a branch dies as soon as
  its colour bound cannot beat the incumbent. The incumbent is seeded by
  greedy independent sets (degree-order, plus a minimum-degree pass on
  sparse cores), and irregular sparse cores are relabelled by increasing
  degree so the colouring bound starts tight; dense and near-regular
  cores skip the relabelling because their search is already short.

Graphs are held as integer bitmasks throughout, so neighbourhood
operations are single big-int operations and duplicate or reversed edge
lines fold into the masks at parse time.

## Measured verification

- All 3 public examples from the bounty kit pass byte-for-byte, including
  the 38-graph practice batch of random regular graphs (40 vertices,
  degree 3–13), solved in **37 ms** of solver time locally.
- **3,009 graphs verified** against brute-force enumeration (3,000 random
  graphs of 1–14 vertices across densities 0.0–1.0, plus structured cases
  with known answers: C5, C40, star, path, K40, K20,20, empty graph,
  disjoint triangles).
- Synthetic 64-graph batches mirroring the described hidden families,
  local solver time: dense 7 ms, complement-of-sparse 6 ms, complete
  multipartite 6 ms, bipartite 10 ms, planted-cover 13 ms, medium-density
  23 ms, sparse 24 ms, circulant 39 ms, trees 4 ms.

## Run it

In grading, the program reads the batch from the single file in `/input`
(`<id>.in`) and writes one integer per line to `/output/<id>.out`:

```sh
python3 -P -s main.py
```

For a local check with a sample file (first line `T`, then per graph
`N M` followed by `M` edge lines), answers go to standard output:

```sh
python3 main.py sample.txt
```

## Limits

- Input contract: `1 <= T <= 64`, `1 <= N <= 40`, edges may repeat in
  either order; answers are exact optima, one per line, in input order.
- No network, no third-party packages, deterministic output.
- The exact search is exponential in the worst case (the problem is
  NP-hard), but at 40 vertices the colouring bound keeps every tested
  family far inside the 1.9-second per-test cap.

---

<sub>Entered on [make.fun](https://make.fun/?ref=kn9de2q1&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
