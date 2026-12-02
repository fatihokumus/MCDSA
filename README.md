# MCDSA: Connected Dominating Set Construction with Incremental Malatya Centrality

This repository contains the reference implementation of **MCDSA** (Malatya Connected Dominating Set Algorithm), a constructive heuristic for the minimum connected dominating set (MCDS) problem, as described in

> Ş. Karcı Şen, F. Okumuş, S. Özekes. *A Constructive Framework for the Minimum Connected Dominating Set Problem Using Incremental Malatya Centrality.* Manuscript submitted for publication, 2026.

## Problem

Let $G=(V,E)$ be a connected undirected graph. A set $S \subseteq V$ is a *dominating set* if every vertex outside $S$ has a neighbor in $S$, and a *connected dominating set* (CDS) if, in addition, the subgraph induced by $S$ is connected. The MCDS problem asks for a CDS of minimum cardinality. It is NP-hard, and connected dominating sets are used as virtual backbones in wireless ad hoc and sensor networks.

## Method

MCDSA builds a CDS in four stages.

1. **Domination.** Vertices are colored white (uncovered), gray (covered) or black (selected). The seed vertex is the vertex with the largest first-order Malatya centrality. Each later step selects the non-black vertex with the highest score among the candidates with at least two white neighbors; the threshold is relaxed to one when no such candidate remains. The selected vertex becomes black and its white neighbors become gray. The stage ends when every vertex is covered.
2. **Connection.** Vertices adjacent to at least three, and then at least two, distinct components of the black subgraph are added as bridges (at most 10 rounds). The remaining components are joined by a multi-source breadth-first search from all black vertices: when two search regions meet for the first time, which is checked with a union–find structure, the vertices on both search paths are added.
3. **Pruning.** First, the connectors added by the breadth-first search are tested. General pruning initially queues selected vertices in increasing internal index with degree-band tags (1, 2 or at least 3), updates and requeues affected neighbors after deletions, and repeats until a round removes nothing or eleven rounds have run. A vertex is removed when every vertex in its closed neighborhood stays dominated and its neighbors in the set stay connected without it.
4. **Exchanges.** A vertex outside the set and adjacent to it is inserted when at least two set vertices then become deletable under the same exact rule; otherwise the trial is undone ((2,1) exchange). A final general pruning pass follows. Optional (3,2) exchanges keep a neutral exchange only if it enables a (2,1) exchange nearby.

### Malatya centrality

For a vertex $v$ with degree $d(v)$, let $a(v)$ be its number of white neighbors. The first-order Malatya centrality is

$$M_1(v) = a(v)\sum_{u\in N(v)} \frac{1}{d(u)}.$$

### Selection score

$$s(v) = \alpha\, M_1(v)\,[1+\lambda\, a(v)] + \beta\, p(v) + \gamma\, a(v) + \delta\, b(v) - \pi\,\mathbb{1}[b(v)=0],$$

where $p(v)$ is the number of degree-one neighbors of $v$, $b(v)$ is the number of selected (black) neighbors of $v$, and $\lambda = 0.5\,\ln(1+\max(1, 2m/n))$.

| Parameter | Value |
|---|---|
| $\alpha$ | 0.6 (`--alpha`) |
| $\beta$ | 0.7 |
| $\pi$ (penalty for no selected neighbor) | 3 |
| $(\gamma,\delta)$ while covered vertices $< 0.4n$ | (1.8, 1.0) |
| $(\gamma,\delta)$ while covered vertices $< 0.7n$ | (1.4, 0.7) |
| $(\gamma,\delta)$ otherwise | (1.1, 0.35) |

### Incremental score maintenance

The sum $\sum_{u\in N(v)} d(v)/d(u)$ depends only on the fixed degrees; it is accumulated once in adjacency order, and $M_1(v)$ is evaluated as that sum times $a(v)$ divided by $d(v)$, the same floating-point expression as a full scan. When a selection covers a set $C$ of new vertices, $a(\cdot)$ is decremented and $M_1$ is re-evaluated exactly on $N(C)$. Within a fixed score phase, MCDSA refreshes heap candidates in $C$, in $N(C)$ and in the neighborhood of the selected vertex, whose black-neighbor counts change. When the coverage-dependent weights change, all eligible scores are refreshed by rebuilding the heap. Lazy deletion uses per-vertex versions, rather than a floating-point tolerance. Ties are broken by the larger vertex index. Mode `--ablation=full-recompute` recomputes all centralities and rebuilds the entire heap after every selection; the test suite checks that both modes select the same vertices.

### Exact connectivity test

Pruning and exchanges delete a vertex $v$ only if its selected neighbors remain connected without $v$. The test starts a breadth-first search from every selected neighbor of $v$ and advances them in round-robin order; searches that meet are merged. It answers *connected* when one class remains and *disconnected* as soon as every search of one class is exhausted. A negative answer therefore costs about the size of the smallest separated side instead of the whole selected set. The decisions are identical to a single full search.

During deletion-only pruning, MCDSA also keeps an exact cut-vertex cache. At the start of each pruning pass an iterative Tarjan scan finds every cut vertex of the selected subgraph and the size $b$ of the smallest component that its removal would leave; a failed search records the same bound. Deletions never merge components, so such a vertex remains a cut vertex until $b$ further vertices have been deleted, and it is rejected without a new search. This matters on backbones made of long chains (road networks), where a single rejection can otherwise cost half of the selected set.

The exchange phase inserts vertices, so the cache above does not apply there. Instead, the exchange phase keeps a DFS snapshot of the selected subgraph $G[S]$ (discovery times, subtree intervals and low-links). For $x \in S$ and an inserted $w \notin S$, $G[S \cup \{w\} \setminus \{x\}]$ is connected exactly when $w$ is adjacent to every component of $G[S \setminus \{x\}]$; these components are the child subtrees $c$ of $x$ with $\mathrm{low}(c) \ge \mathrm{disc}(x)$, plus the rest of the tree when $x$ is not the root. Most exchange trials fail and are undone, so $S$ stays unchanged between accepted exchanges and each such test costs $O(\deg(w)\log\deg(x))$. After an accepted exchange, exact searches are used until their accumulated cost exceeds that of rebuilding the snapshot. Both answers are exact, so the exchange decisions are identical to those of the plain search.

### Complexity

The initial centralities take $O(n+m)$ time. A selection that covers the set $C$ scans the adjacency lists of $C$ to update $a(\cdot)$ and $M_1$ in $O(1)$ per affected vertex, refreshes the affected candidates in the heap, and pushes the neighbors of the selected vertex. Heap insertion and removal cost $O(\log H)$ where $H$ is the number of stored entries, including stale entries; obsolete entries are removed lazily. At most two score-phase changes and one threshold relaxation each rebuild the heap in $O(n\log n)$ time. Each bridge round and the multi-source search take $O(n+m)$ time. The connectivity test costs $O(n+m)$ per tested vertex in the worst case. One round of candidate generation for exchanges costs $O(n+m)$, because every privately dominated vertex belongs to a single set vertex; each accepted exchange reduces the set, so the exchange phase terminates. After 2,000 s of pruning, the default (non-ablation) mode replaces the exact connectivity test with a conservative test restricted to the set vertices within distance two of the candidate, so the result stays a valid CDS.

## Build

A C++17 compiler is required; there are no external dependencies.

```bash
make
# or
g++ -O2 -std=c++17 -o mcdsa src/mcdsa.cpp
```

Run `make test` from the repository root. The construction tests compare both construction modes with a full-recomputation, direct-scan oracle that does not call the production centrality, score, phase or selection functions: all labelled connected simple graphs on 2–5 vertices, 2,000 seeded random connected graphs, the 16-vertex phase-transition regression, per-step centrality equality and sub-epsilon stale heap entries (2,772 graphs). The ablation test repeats the oracle comparison with and without the centrality term and the exchange phase (3,088 checks). These are correctness checks, not performance benchmarks or evidence of optimal CDS size.

The connection tests exhaust all labelled connected simple graphs on 1–6 vertices and all nonempty source sets. An independent reachability oracle checks source preservation, connected output and preservation of domination; 2,000 larger random graphs are checked with sorted and shuffled adjacency lists. Structural tests exhaust the same small graph family for feasibility and the cut-vertex proposition, test pruning from every feasible superset of its required internal vertices with both exact and local checks, compare deletion decisions with independent CDS checks through five vertices, and check that the exchange phase in both (2,1) and (3,2) modes returns a CDS no larger than the pruned set (54,950 checks). The 15-vertex example has no CDS smaller than five. Two seven-vertex fixtures document the limits: on `minimal_not_minimum7.csv` pruning alone stops at the inclusionwise minimal set {1, 2, 4}, and the exchange phase reaches the optimum {1, 6}; on `exchange_not_minimum7.csv` MCDSA returns the inclusionwise minimal set {1, 2, 4, 6}, whereas {1, 3, 6} is optimal.

### Why the BFS connection is safe

Each discovered vertex inherits its parent's source. Whenever a vertex is selected, its entire parent chain to that source is selected as well. Adding a path can therefore stop at the first selected vertex: its remaining suffix is already selected. Each successful union joins two source classes through the examined edge and these selected parent paths. Every DSU class thus represents sources that are actually connected, though some physical connections may precede their DSU union. Connectivity of the original graph makes the graph of owner-region adjacencies connected; examining all boundary edges eventually unites all source classes. Every inserted connector is linked to its source, so the final selected subgraph is connected. This establishes feasibility, without claiming a minimum number of connectors.

### Scope of structural optimality

For a connected graph with at least three vertices, if every non-leaf vertex is a cut vertex, the non-leaf set is the unique minimum CDS. Every CDS must contain all cut vertices, the non-leaf set itself is connected and dominating, and the first general pruning pass removes any selected leaves; exchanges only accept strict reductions, so they keep this set. The result follows from feasibility and leaf pruning independently of centrality scores. For general graphs, safe pruning and even inclusionwise minimality do not imply minimum cardinality; the fixtures above give a counterexample with and without exchanges. Bounded pruning and the conservative local test provide no general inclusionwise-minimality guarantee.

## Input format

The input is a plain-text edge list with one edge per line, given as `u,v` with one-based vertex identifiers. Additional comma-separated fields, self-loops and duplicate edges are ignored. Isolated vertices are discarded. If the graph is disconnected, MCDSA is applied to its largest connected component.

To convert a DIMACS file (`e u v` lines):

```bash
awk '$1=="e"{print $2","$3}' graph.col > graph.txt
```

To convert a whitespace-separated, zero-based SNAP file (comment lines start with `#`):

```bash
awk '!/^#/{print $1+1","$2+1}' graph.txt > graph_csv.txt
```

## Usage

```bash
./mcdsa <edge-list> [--ablation=incremental|full-recompute] [--swap=none|21|32] [--bridge=fixed|dsu] [--alpha=<value>] [--out=<file>]
```

| Option | Effect |
|---|---|
| (none) | Default algorithm: (2,1) exchanges, fixed-label bridges, $\alpha = 0.6$ |
| `--ablation=incremental` | Default algorithm with the exact connectivity test throughout pruning; prints the construction time and the selection order |
| `--ablation=full-recompute` | Recomputes all centralities after every selection (reference for the incremental maintenance) |
| `--swap=none` | Disables the exchange phase (construction, connection and pruning only) |
| `--swap=21` | (2,1) exchanges (default) |
| `--swap=32` | (2,1) exchanges followed by (3,2) exchanges; slower |
| `--bridge=dsu` | A bridge candidate is added only if it still joins distinct components, which are merged on addition |
| `--alpha=<value>` | Weight of the centrality term; `--alpha=0` removes it |
| `--out=<file>` | Writes the CDS, one vertex per line |

The program prints the sizes after each stage, the running time, and whether the result is dominating and connected on the input graph. The last line, `FINAL_CDS`, lists the vertices of the CDS using the identifiers of the input file.

### Example

`examples/example15.txt` is the 15-vertex graph used in the illustrative example of the paper.

```bash
./mcdsa examples/example15.txt --ablation=incremental
```

```
...
SELECTION_ORDER 5 9 10 14
FINAL_CDS 5 8 9 10 14
```

The dominating stage selects $v_5, v_9, v_{10}, v_{14}$, which form two components. The bridge stage adds $v_7$ and $v_8$, and pruning removes $v_7$. The final set $\{v_5, v_8, v_9, v_{10}, v_{14}\}$ is a minimum CDS of this graph, so the exchange phase finds no improvement.

## Controlled BFS and IS comparisons

Build the comparison executable with `make cds_compare` and run, for example:

```bash
./cds_compare examples/example15.txt bfs
./cds_compare examples/example15.txt is
./cds_compare examples/example15.txt mcdsa-common
./cds_compare examples/example15.txt mcdsa
```

All four modes use the same `prepare_graph` function and report identifiers from the original input. Both baseline constructors choose a maximum-degree BFS root, breaking ties by the smallest original identifier, and visit neighbors in ascending original identifier order. The BFS constructor takes all vertices with at least one child in that rooted spanning tree. The IS constructor greedily builds a maximal independent set in `(BFS depth, original identifier)` order, then processes those independent vertices in that order, adding each parent path until it reaches the existing backbone. A singleton graph is supported by the constructor helpers; the edge-list pipeline retains components with at least one edge.

Common-pruning modes omit the exchange phase by default; `--exchanges` applies the same exchange phase after common pruning, and `--no-exchanges` disables it for `mcdsa`. Records include `pruned_size` (before exchanges) and `exchange_seconds`.

The primary comparison applies exactly the same `prune_set` function to the connected outputs of `bfs`, `is` and `mcdsa-common`: the same ordering, eleven-pass cap, domination counts and full connectivity check. Each JSON record contains both the unpruned and pruned sets and their sizes. `mcdsa` is an additional production control: it retains the extra connector-specific pruning pass before general pruning. That extra pass can change the deletion trajectory and is not assumed to improve the final cardinality. The wall-clock switch to local checks is disabled in every mode. Both raw and final sets must pass a strict validator covering every vertex in the processed component.

For serial repeated runs with rotated method order:

```bash
python3 experiments/run_baselines.py \
  --data-dir /path/to/edge-lists \
  --output-dir results/baselines_run \
  --repeats 5 [--exchanges]
```

The default suite contains the six controlled graphs. `--suite large` selects the 31 large graphs; alternatively, supply input filenames after the options. Inputs must already use the comma-separated format described above. The runner refuses a nonempty output directory and records raw per-run sets in `runs.jsonl`, summary sizes and median times in `summary.json` and `summary.csv`, and input/source/binary hashes, compiler, environment and exact protocol in `provenance.json`. File loading, preprocessing, validation and result serialization are excluded from algorithm times; constructor bookkeeping and discarded diagnostic formatting are included. Construction and pruning times are reported separately. Repeated deterministic runs measure timing variability, not independent samples of solution quality. These results must not be mixed with the earlier cached-priority experiments or interpreted as a completed statistical analysis.

The verified classical inputs are described in `data/classical56/README.md`. Use `--suite classical --data-dir data/classical56/processed` for the exact 20 DIMACS and 36 BHOSLIB graphs in the manuscript. This mode requires the verified conversion manifest, checks input hashes before running and matches each processed n/m against the manuscript. `experiments/summarize_baselines.py <results-directory>` creates a per-graph `comparison.csv` and descriptive win/tie/loss counts. The completed `results/baselines_classical56/` run contains 1,120 executions; under common pruning, MCDSA is smaller than either baseline on 51 graphs and equal on five. All four methods return valid sets, with identical sets across the five repetitions of each method.

The 15-vertex example yields BFS 7 → 5, IS 10 → 5 and MCDSA 6 → 5 after common pruning. Thus comparison with the unpruned baselines alone would overstate the difference on this example. `make test` includes exhaustive small-graph constructor checks, independent feasibility checks, original-ID tie rules under relabelling, shared preprocessing and parity with both common pruning and the production MCDSA result.

## Controlled ablations

`make cds_ablation` builds a JSON interface for four per-call modes: `m1` (default), `no-centrality` (centrality weight $\alpha = 0$; the seed is still chosen by $M_1$), and `m1-no-exchanges` and `no-centrality-no-exchanges`, which disable the exchange phase. Seed tie rules, random seed 42, candidate thresholds, coverage-dependent weights, connection and production pruning remain identical. Exact connectivity checks are used throughout.

```bash
./cds_ablation examples/example15.txt m1
python3 experiments/run_ablation.py --output-dir results/ablation_run --repeats 5 examples/example15.txt
```

The JSON includes the original-ID seed, selection sequence, dominating, bridge, connected, connector-pruned, pruned (before exchanges) and final sizes, connected and final memberships, domination, connection, both pruning and exchange times. Domination timing includes algorithm setup and initial centrality calculation; connection timing covers the interval after domination and before pruning, including stage bookkeeping. Loading/preprocessing and independent output validation are excluded. The runner stores raw per-run JSON, sources, compiler options and hashes, rotates method order, refuses existing output and checks deterministic selections across repeats. Repetitions measure timing variability, not independent quality samples. Final and pre-pruning connected sets pass strict feasibility checks.

## FastCDS and 1hopReason comparison

The authors' FastCDS source is pinned to commit `7a16591808aa56dd4a499f1b9daca528435472ad` from https://github.com/shaowei-cai-group/FastCDS. `third_party/FastCDS/UPSTREAM.json` records the original file hashes. The embedded MIT notice is retained. `experiments/build_fastcds.py` verifies these hashes and creates a separate integration copy: it adds missing returns to three boolean functions whose return values are ignored, resets the algorithm clock after graph construction, exports an algorithm timer and records the initial and subsequent incumbents. The generated patch and build metadata accompany every run; search decisions are unchanged. Integration tests compare the original and integrated constructor sets on 40 random connected graphs and independently validate exported sets.

`experiments/run_fastcds.py` prepares each component once, exports the same local identifiers for both solvers and retains the original-ID mapping. All executables use the same compiler and `-O2 -std=c++17`. Methods run serially in rotated order. Records distinguish production MCDSA, MCDSA with common pruning, the upstream `--only_init=1` 1hopReason constructor, that constructor followed by the identical general pruning routine, and full FastCDS. `cds_interop improve <graph> <solution>` applies the identical general pruning followed by the MCDSA exchange phase to an external solution, for example the 1hopReason constructor output. Real-world graphs use upstream `--for_small_ins=0`; classical graphs require `--classical` and use `--for_small_ins=1`. MCDSA retains its fixed seed 42; `--seeds` selects FastCDS/1hopReason seeds.

Algorithm times use elapsed wall time, not CPU time. They exclude graph loading/building; FastCDS building also allocates solver arrays, so allocation boundaries are implementation-specific. Whole-process wall time is recorded separately. FastCDS algorithm time includes its preprocessing, construction and local search. Both the full-budget result and its incumbent at each MCDSA completion time are recorded. A late termination is recorded separately from the time when the best solution was found; only solutions found within the budget qualify. Every final set is independently checked for domination and connectivity. Short integration runs are validation evidence, not the 3,600-second experimental results.

The selected initial long-budget group is six controlled graphs, one seed (1), 3,600 seconds per graph:

```bash
python3 experiments/run_fastcds.py \
  --data-dir /path/to/CodeCPP \
  --output-dir results/fastcds_controlled6_3600_seed1 \
  --cutoff 3600 --seeds 1 --purpose controlled-six-long-budget
```

Logs are persisted while each search runs. `progress.json` identifies the current method; each completed graph/seed has an atomic checkpoint in `cases/`. Resume with the same command plus `--resume`; configuration, input, source and binary hashes must still match. A partial graph/seed is rerun. `provenance.json` reports completion or an error explicitly. A single seed supports a controlled pilot comparison, not confidence intervals or a stochastic performance claim.

## Benchmarks

The experiments in the paper use the DIMACS and BHOSLIB benchmark graphs and 31 large real-world graphs from the Stanford Large Network Dataset Collection (SNAP) and the Network Data Repository. These data sets are not redistributed here; they are available from their original sources. The seed of the pseudorandom tie-breaking key used for the seed vertex is fixed (42), so every run is deterministic.

## Repository structure

```
src/mcdsa.cpp           implementation
src/cds_compare.cpp     controlled BFS/IS/common-pruning comparisons
src/cds_ablation.cpp    centrality and exchange ablations
src/cds_interop.cpp     export, validation, pruning and exchanges for external solvers
tests/                  correctness tests (make test)
examples/example15.txt  example graph from the paper
Makefile
LICENSE
```

## Citation

If you use this code, please cite the paper above. The citation will be updated with publication details.

```bibtex
@unpublished{KarciSen2026MCDSA,
  author = {Karc{\i} {\c{S}}en, {\c{S}}eyda and Okumu{\c{s}}, Fatih and {\"O}zekes, Serhat},
  title  = {A Constructive Framework for the Minimum Connected Dominating Set Problem Using Incremental {Malatya} Centrality},
  note   = {Manuscript submitted for publication},
  year   = {2026}
}
```

## License

This project is released under the MIT License (see `LICENSE`).

## Spark parallel experiment group

`experiments/run_spark.py --output-dir results/spark_all87_seed1_3600` runs all 31 large and 56 classical graphs. It creates ten graph workers pinned to the DGX Spark Cortex-X925 cores (CPU maximum frequency 3,900 MHz). Each worker runs one graph's FastCDS/1hopReason comparison (seed 1, cutoff 3,600 seconds), four ablations of the centrality term and the exchange phase (five deterministic timing repetitions) and BFS/IS comparisons (five repetitions), then takes the next graph. There is at most one solver per assigned core. GPU acceleration is not used. A content-keyed compiler cache avoids compiling identical per-graph binaries repeatedly and is recorded in the experiment source manifest.

Different graphs share memory, cache and power limits. These are parallel throughput runs; their times must not be pooled with Mac runs or presented as isolated single-process measurements. Only one stochastic seed is used. Source snapshots, per-method provenance, full solver logs, original-ID solution memberships and feasibility checks accompany the results. The top-level `events.jsonl`, ten-second `status.json`, `resources.jsonl`, `live_incumbents.json` and `all_results.jsonl` support live monitoring and later analysis. Live incumbents remain provisional until a final solution is independently validated. Failures are retained explicitly. The orchestrator runs in a detached tmux session so closing SSH does not stop the experiments.

For a live terminal view on Spark:

```bash
watch -n 10 'python3 ~/MCDSA/experiments/spark_status.py ~/MCDSA/results/spark_all87_seed1_3600'
```

### Rerun without FastCDS

FastCDS results from an earlier run can be reused. The options below run only the new MCDSA pipeline, its ablations, the BFS/IS/common-pruning comparisons with and without the exchange phase, and the 1hopReason constructor (`--only_init=1`, no local search) with common pruning, with and without exchanges (`experiments/run_onehop.py`):

```bash
python3 experiments/run_spark.py --output-dir results/spark_m1_exchanges \
  --skip-fastcds --onehop --baseline-exchanges --repeats 5
```

`--graphs <stem> ...` restricts the run to selected graphs. Without these options the orchestrator behaves as before.
