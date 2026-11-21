# MCDSA: Connected Dominating Set Construction with Incremental Malatya Centrality

This repository contains the reference implementation of **MCDSA** (Malatya Connected Dominating Set Algorithm), a constructive heuristic for the minimum connected dominating set (MCDS) problem, as described in

> Ş. Karcı Şen, F. Okumuş, S. Özekes. *MCDSA: A New Algorithm for Connected Dominating Set Construction with Incremental Malatya Centrality.* Manuscript submitted for publication, 2026.

## Problem

Let $G=(V,E)$ be a connected undirected graph. A set $S \subseteq V$ is a *dominating set* if every vertex outside $S$ has a neighbor in $S$, and a *connected dominating set* (CDS) if, in addition, the subgraph induced by $S$ is connected. The MCDS problem asks for a CDS of minimum cardinality. It is NP-hard, and connected dominating sets are used as virtual backbones in wireless ad hoc and sensor networks.

## Method

MCDSA builds a CDS in three stages.

1. **Domination.** Vertices are colored white (uncovered), gray (covered) or black (selected). The seed vertex is the vertex with the largest second-order Malatya centrality. Each later step selects the non-black vertex with the highest score among the candidates with at least two white neighbors; the threshold is relaxed to one when no such candidate remains. The selected vertex becomes black and its white neighbors become gray. The stage ends when every vertex is covered.
2. **Connection.** Vertices adjacent to at least three, and then at least two, distinct components of the black subgraph are added as bridges (at most 10 rounds). The remaining components are joined by a multi-source breadth-first search from all black vertices: when two search regions meet for the first time, which is checked with a union–find structure, the vertices on both search paths are added.
3. **Pruning.** First, the connectors added by the breadth-first search are tested. Then all vertices in the set are tested, in bands of set degree 1, 2 and at least 3, and this is repeated until a round removes nothing. A vertex is removed when every vertex in its closed neighborhood stays dominated and its neighbors in the set stay connected without it.

### Malatya centrality

For a vertex $v$ with degree $d(v)$, let $a(v)$ be its number of white neighbors. The first- and second-order Malatya centralities are

$$M_1(v) = a(v)\sum_{u\in N(v)} \frac{1}{d(u)}, \qquad M_2(v) = \frac{a(v)}{d(v)^2}\sum_{u\in N(v)} \frac{M_1(v)}{M_1(u)},$$

where terms with $M_1(u)=0$ are omitted.

### Selection score

$$s(v) = \alpha\, M_2(v)\,[1+\lambda\, a(v)] + \beta\, p(v) + \gamma\, a(v) + \delta\, b(v) - \pi\,\mathbb{1}[b(v)=0],$$

where $p(v)$ is the number of degree-one neighbors of $v$, $b(v)$ is the number of selected (black) neighbors of $v$, and $\lambda = 0.5\,\ln(1+\max(1, 2m/n))$.

| Parameter | Value |
|---|---|
| $\alpha$ | 0.6 |
| $\beta$ | 0.7 |
| $\pi$ (penalty for no selected neighbor) | 3 |
| $(\gamma,\delta)$ while covered vertices $< 0.4n$ | (1.8, 1.0) |
| $(\gamma,\delta)$ while covered vertices $< 0.7n$ | (1.4, 0.7) |
| $(\gamma,\delta)$ otherwise | (1.1, 0.35) |

### Incremental score maintenance

When a selection covers a set $C$ of new vertices, $a(\cdot)$ and $M_1$ change only on $N(C)$, and $M_2$ changes only on the closed neighborhood of $N(C)$. MCDSA recomputes centralities and scores only on these vertices and keeps the candidates in a max-heap with lazy deletion. Ties are broken by the larger vertex index. This local maintenance gives the same selection sequence as recomputing all centralities after every selection (mode `--ablation=full-recompute`).

### Complexity

The initial centralities take $O(n+m)$ time. A selection that covers the set $C$ costs time proportional to the sum of degrees of the vertices within distance two of $C$, plus $O(\log n)$ for each heap update. Each bridge round and the multi-source search take $O(n+m)$ time. In the worst case, the exact connectivity test in pruning takes $O(n+m)$ time per tested vertex. After 2,000 s of pruning, the default mode replaces it with a conservative test restricted to the set vertices within distance two of the candidate, so the result stays a valid CDS.

## Build

A C++17 compiler is required; there are no external dependencies.

```bash
make
# or
g++ -O2 -std=c++17 -o mcdsa src/mcdsa.cpp
```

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
./mcdsa <edge-list> [--ablation=incremental|full-recompute|no-greedy-mc2] [--out=<file>]
```

| Option | Effect |
|---|---|
| (none) | Default algorithm |
| `--ablation=incremental` | Default algorithm with the exact connectivity test throughout pruning; prints the construction time and the selection order |
| `--ablation=full-recompute` | Recomputes all centralities after every selection (reference for the incremental maintenance) |
| `--ablation=no-greedy-mc2` | Sets $\alpha=0$ in the selection score; the seed vertex is still chosen by $M_2$ |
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

The dominating stage selects $v_5, v_9, v_{10}, v_{14}$, which form two components. The bridge stage adds $v_7$ and $v_8$, and pruning removes $v_7$. The final set $\{v_5, v_8, v_9, v_{10}, v_{14}\}$ is a minimum CDS of this graph.

## Benchmarks

The experiments in the paper use the DIMACS and BHOSLIB benchmark graphs and 31 large real-world graphs from the Stanford Large Network Dataset Collection (SNAP) and the Network Data Repository. These data sets are not redistributed here; they are available from their original sources. The seed of the pseudorandom tie-breaking key used for the seed vertex is fixed (42), so every run is deterministic.

## Repository structure

```
src/mcdsa.cpp           implementation
examples/example15.txt  example graph from the paper
Makefile
LICENSE
```

## Citation

If you use this code, please cite the paper above. The citation will be updated with publication details.

```bibtex
@unpublished{KarciSen2026MCDSA,
  author = {Karc{\i} {\c{S}}en, {\c{S}}eyda and Okumu{\c{s}}, Fatih and {\"O}zekes, Serhat},
  title  = {{MCDSA}: A New Algorithm for Connected Dominating Set Construction with Incremental {Malatya} Centrality},
  note   = {Manuscript submitted for publication},
  year   = {2026}
}
```

## License

This project is released under the MIT License (see `LICENSE`).
