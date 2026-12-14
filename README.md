# makefun-vertex-cover-20261214

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Kiowayyy2109/makefun-vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Kiowayyy2109/makefun-vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs on at most 40 vertices, in pure Python (standard library only), built for least CPU time. It reads the batch from `/input/<id>.in` and writes one integer per graph to `/output/<id>.out`.

How it works: minimum vertex cover = active vertices − maximum independent set, and a maximum independent set is a maximum clique of the complement graph. Per connected component it applies leaf reductions, solves sparse bipartite components exactly by König's theorem (α = n − maximum matching), seeds an incumbent with a greedy lowest-degree independent set, and finishes with a bitset branch-and-bound on the complement graph whose greedy colouring bounds each branch. Duplicate and reversed edges are idempotent in the adjacency masks; isolated vertices never enter the cover.

## Run it

```sh
python3 main.py < sample.txt
```

(In grading it reads `/input/<id>.in` and writes `/output/<id>.out` instead.)

---

<sub>Entered on [make.fun](https://make.fun/?ref=8b9bbsfs&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
