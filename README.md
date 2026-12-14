# vertex-cover-exact-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Nan-Huai/vertex-cover-exact-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Nan-Huai/vertex-cover-exact-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 undirected graphs of up
to 40 vertices, in pure Python (standard library only). Reads the batch
from `/input/<id>.in` and writes one exact optimum per line to
`/output/<id>.out`.

The solver kernelises each graph (degree <= 1 vertices are taken into a
maximum independent set), finishes sparse bipartite cores with Koenig's
theorem (maximum matching), splits the remaining core into connected
components, and dispatches each component by shape: regular or denser
cores go to a bitset branch-and-bound maximum-clique search on the
complement graph with a greedy-colouring bound, while sparse irregular
cores go to a branch-and-reduce independent-set search branching on a
maximum-degree vertex. Minimum vertex cover = N - maximum independent
set. Duplicate edges and isolated vertices are handled naturally by the
bitmask adjacency.

## Run it

```sh
python3 main.py
```

With no `/input` directory present it falls back to reading stdin and
writing stdout, so the public sample can be checked with
`python3 main.py < sample.txt`.

---

<sub>Entered on [make.fun](https://make.fun/?ref=hc1jzcsx&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
