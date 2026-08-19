# Overview

`topologyR` is an R package for constructing and analyzing **topological structures** from numeric data (with emphasis on time series) and assessing their **connectivity**. The package builds topological spaces from graphs following Nada et al. (2018), with parameter-free visibility graph construction for time series following Lacasa et al. (2008) and Luque et al. (2009), and determines exact topological connectivity via the specialization preorder (McCord, 1966; Stong, 1966). Version 0.2.0 adds **directed visibility graphs**, **bitopological analysis** (Kelly, 1963) for temporal irreversibility, and **Alexandrov topology** from reachability preorders. Version 0.3.0 generalizes the Alexandrov construction to **arbitrary digraphs** (cycles included, via Tarjan condensation), retires the identically-null base-asymmetry index (a theorem of the construction, not a measurement), and documents where each invariant is informative. It targets research and applied analysis where structure among observations matters (*e.g.*, economic cycles, sensor signals, biological sequences).

> **Value Proposition.** *topologyR* provides a reproducible, topology-first workflow to decide whether a numeric time series should be modeled with **global continuous** methods or **segmented/discontinuous** methods.

> **Decision Rule (Topological Guardrail).**
> -- If the induced topology is **connected**, global continuous methods (*e.g.*, splines/kriging) are **supported**.
> -- If it is **disconnected**, global continuity is **not supported**; segment-wise imputation/modeling is required, guided by the exact connected components identified by the specialization preorder.

### Key Features (v0.2.0)

- **Parameter-free graph construction** from time series via Horizontal Visibility Graphs (HVG, $$\mathcal{O}(n)$$) and Natural Visibility Graphs (NVG, $\mathcal{O}(n \log n)$).
- **Directed visibility graphs** with `directed = TRUE`: forward (`out_adjacency`) and backward (`in_adjacency`) directed adjacency lists for constructing bitopological spaces.
- **Exact topology generation** via fixed-point closure under intersections (subbase $\to$ base) and unions (base $\to$ topology), using wavefront propagation with closed neighborhoods $N[v]$ (Nada et al., 2018).
- **Bitopological analysis** (Kelly, 1963): forward topology $\tau^+$ and backward topology $\tau^-$ from directed neighborhoods, with irreversibility indices and pairwise connectedness.
- **Alexandrov topology** $\tau _ {A}$ from reachability preorders on the directed DAG, computed via bitset propagation in $\mathcal{O}\left(\dfrac{n \cdot m}{64}\right)$.
- **Resolution hierarchy**: $\tau _ {A} \subseteq \tau^+ _ {\text{Nada}}$ always holds; the difference $\left\vert \mathcal{B} _ {\text{Nada}} \right\vert - \left\vert \mathcal{B} _ {A} \right\vert$ quantifies additional topological information captured by the Nada intersection/union closure.
- **Exact topological connectivity** via the specialization preorder (McCord, 1966; Stong, 1966), computed from the base alone without requiring topology enumeration.
- **High-performance C++ backend** via Rcpp with shared bitset infrastructure (`bitset_ops.h`), compile-time template dispatch for $n \leq 192$, and OpenMP support.
- **Arbitrary sample size** ($n = 1$ to $n > 10{,}000$).
- **Safety limits** (`max_base_sets`, `max_open_sets`) with informative termination and completeness indicators.
- **Legacy threshold-based functions** retained for comparison and backward compatibility.
- **CRAN-compliant** architecture.

### What changed in v0.3.0

- **`generate_alexandrov_topology()` accepts any digraph and reports which case it got.** Up to 0.2.0 the propagation assumed -- without checking -- that every edge goes from a lower to a higher vertex index (what visibility graphs produce). On any other input it returned a valid-looking and *wrong* topology, silently. The construction now handles three regimes: index-ordered DAG (the original engine, verified bit-identical against stored 0.2.0 goldens), DAG in arbitrary vertex order (re-indexed along a topological order), and digraphs with directed cycles (computed on the Tarjan condensation and expanded back -- a bijection on open sets, so every reported field transfers exactly). New result fields `input_index_ordered`, `input_acyclic` and `collapsed_classes` declare what happened; a new argument `expect = "index_ordered_dag"` turns the old implicit precondition into a verified contract that fails loudly, naming the offending edge.
- **`irreversibility_base` was retired.** The normalized asymmetry of the two base sizes is **identically zero by a theorem**: the two base families are the intents and extents of the formal context of the visibility relation, and the Galois connection makes them equinumerous (Ganter & Wille, 1999; Birkhoff, 1940) -- for every digraph, not only visibility graphs. An identically null index does not measure. The two base sizes remain reported separately, and the theorem (with its proof sketch and the one exception: truncated closures, flagged by `base_complete = FALSE`) is on the manual page of `bitopology_invariants()`.
- **The Alexandrov branch is documented as constant on visibility graphs.** Consecutive observations always see each other, so reachability is the total order and $\tau_A$ is the same chain of upsets $\{i, \dots, n\}$ for every series: `alexandrov_base_size` $= n$, `alexandrov_components` $= 1$, and the resolution-gain fields reduce to $|\mathcal{B}| - n$. These fields are genuinely informative for *general* digraphs; for visibility graphs they are properties of the graph class, not of the series. Callers that consume only the Nada side can pass `alexandrov = FALSE`.


# The Problem

Analysts often need to reason about relationships among observations --- not only pairwise similarity, but **neighborhood structure** and **coverage** --- to answer questions like: *Are observations jointly connected under a structural rule? How fine or coarse is the induced topology? Does the system constitute a coherent unit or is it fragmented into disjoint components?*

Traditional clustering or distance-only diagnostics overlook the algebra of open sets and bases that define a topology. A practical, programmable workflow is needed to:

* Construct graphs from time series **without arbitrary parameters**.
* Build subbases and bases via **correct fixed-point closure** (not pairwise-only intersections).
* Determine **exact topological connectivity** (not graph-connectivity heuristics).
* Identify **exact connected components** that partition the space.
* Explore how different graph construction methods change the structure.

### What was wrong with v0.1.2

Version 0.1.2 had three structural correctness issues:

1. **Parameter-dependent graph construction.** Neighborhoods were built via metric thresholds ($|x_i - x_j| \leq \epsilon$), making results critically dependent on the arbitrary choice of $\epsilon$. Different threshold methods produced base sizes varying by a factor of 7x on the same data.

2. **Incomplete closure operations.** The intersection closure (subbase $\to$ base) performed only pairwise intersections, missing sets obtainable only from three or more subbase elements. The union closure (base $\to$ topology) had the same issue.

3. **Insufficient connectivity checks.** All three connectivity functions (`is_topology_connected`, `is_topology_connected2`, `is_topology_connected_manual`) tested necessary but not sufficient conditions for topological connectivity. They could report "connected" when the space was actually disconnected.


# The Solution

`topologyR` v0.2.0 delivers a principled, corrected pipeline:

1. **Graph construction** from a time series via parameter-free visibility graphs (HVG or NVG), with optional directed mode.
2. **Closed neighborhoods** $N[v] = \{v\} \cup N(v)$ as subbase, following Nada et al. (2018).
3. **Base generation** by fixed-point closure under finite intersections (wavefront propagation), with safety limit (`max_base_sets`).
4. **Exact connectivity** via the specialization preorder on the base, without requiring topology enumeration.
5. **Optional topology enumeration** (closure under unions, with safety limit `max_open_sets`), with optional axiom verification.
6. **Directed bitopological analysis**: forward topology $\tau^+$ from $N^+[v]$, backward topology $\tau^-$ from $N^-[v]$, Alexandrov topology $\tau_A$ from reachability upsets, with irreversibility indices and pairwise connectedness (Kelly, 1963).
7. **Threshold and factor exploration** (legacy path) for comparison with the graph-theoretic approach.


# Key Innovation

## Topological Invariants for Mathematical Validation of Analytical Methods

### The Fundamental Problem

In sequential data analysis, we constantly face a methodological paradox: we apply imputation techniques based on continuity assumptions without first verifying whether these assumptions are mathematically valid. This practice constitutes one of the most widespread methodological errors in econometrics, neuroscience, and climatology. The `topologyR` package solves this fundamental problem by revealing topological invariants from graph-induced structures to infer global systemic properties.

### The Topological Solution

The package addresses this problem through topological elevation of one-dimensional data. This process systematically transforms:

1. **Time series** $\to$ **Visibility graph:** Temporal dynamics become a parameter-free graph structure (HVG or NVG).
2. **Graph neighborhoods** $\to$ **Topological subbase:** Closed neighborhoods $N[v]$ generate the fundamental structure.
3. **Fixed-point closure** $\to$ **Base and topology:** Wavefront propagation under intersections and unions reveals the complete structure.
4. **Specialization preorder** $\to$ **Exact connectivity and components:** The McCord--Stong theory of finite topological spaces determines exact connected components in polynomial time from the base alone.

### The Theoretical Framework: Connectivity and Methodological Validity

The revelation of topological structure has a fundamental consequence: it determines which family of analytical methods is mathematically valid for the analyzed dataset.

#### Case I: Connected Topology

When topological analysis reveals connectivity, the data is consistent with a single underlying continuous process (given adequate sampling and noise levels). Valid methods include:

- Linear and polynomial interpolation
- Cubic splines
- Kriging and geostatistical methods
- Moving average imputation
- Continuous kernel-based methods

Topological connectivity provides rigorous mathematical justification for assuming global continuity in the system.

#### Case II: Disconnected Topology

When topology reveals disjoint components, no single continuous function exists that connects the entire system. This fundamentally invalidates global continuous methods. Required methods include:

- Independent imputation by connected component
- Regime-switching models
- Conditional imputation by segment
- Hot-deck restricted to each component
- Finite mixture models

Applying global continuous methods in this case constitutes a fundamental methodological error: assuming continuity where it cannot mathematically exist.

### The Critical Distinction: Global vs Local Properties

The validity of methods depends on the type of properties sought.

**Global properties** (depend on relationships between *all* points, require topological connectivity):

- *Econometrics:* complete period mean, secular trend, systemic volatility, complete economic cycles, cointegration relationships, long memory (Hurst exponent).
- *Neuroscience:* total inter-hemispheric coherence, global neural network synchronization, sustained brain states.
- *Climatology:* centennial warming trends, global circulation patterns, climate teleconnections.

**Local properties** (depend on restricted neighborhoods, valid within each connected component):

- Instantaneous volatility in small windows.
- Local derivatives and point-to-point rates of change.
- Clusters and groupings in specific segments.
- Low-order autocorrelation (AR(1), AR(2)).
- Local inflection points.
- Spectral density in short segments.

### The Fundamental Decision Rule

The `topologyR` package establishes a clear and mathematically grounded decision rule:

1. For **global properties**: topological connectivity is a necessary condition for the validity of continuous methods.
2. For **local properties**: continuous methods are valid within each connected component, regardless of global connectivity.
3. For **mixed analyses**: explicit segmentation is required --- discontinuous methods for global aspects (if disconnected), local continuous methods for each component.

### Brief Comparison: Positioning vs General-Purpose TDA

| Stack | Scope | Multi-scale PH | Higher $\beta$ | Decision rule for imputation |
|:------|:------|:--------------:|:-------:|:-----------------------------|
| **topologyR** | 1D series, $\beta_0$ (connectedness), graph-induced | Limited | No | **Yes: connected $\Rightarrow$ global continuous** |
| GUDHI / Ripser / TDAstats / scikit-TDA | General TDA | **Yes** | **Yes** | No (analyst-driven) |

### Limitations and Risks

1. **Graph choice sensitivity.** Results depend on which visibility graph is used (HVG vs NVG). The NVG, being denser, produces fewer components. Users should compare both and interpret the difference.

2. **Sampling and noise.** Sparse sampling may mimic disconnection; minor overlaps may mimic connection. Connected $\Rightarrow$ continuous should be treated as *prima facie*, not absolute.

3. **Expressivity.** The approach emphasizes $\beta_0$ only. It will not capture higher-order patterns detectable via $\beta_1 / \beta_2$ persistence (Otter et al., 2017).

4. **Scalability.** Topology enumeration can be exponential; however, the specialization preorder computes exact connectivity from the base in polynomial time $\mathcal{O} \left(n^2 \cdot \left\lceil B/64 \right\rceil\right),$ making the connectivity decision scalable to large $n$.

### Conclusions

The central contribution is not merely technical, but epistemological: it transforms data analysis from a heuristic exercise into a mathematically grounded procedure. By revealing the underlying topological structure, the package eliminates arbitrariness in crucial methodological decisions, ensuring that continuity assumptions --- omnipresent in modern quantitative analysis --- have mathematical validity before being applied.

**When it is state-of-the-art.** In **pre-model governance** of time-series workflows where a **binary decision** determines the validity of global continuous imputations or trend modeling, `topologyR`'s connectedness rule is **actionable and rigorous** --- a **novel contribution** in applied R tooling.

**When to complement with PH.** For **early-warning**, **precursor detection**, or **multi-channel** structure, integrate `topologyR` (pre-test) with **persistent homology** (Ripser/GUDHI/TDAstats/scikit-TDA) to capture **subtle multi-scale features** that do not break global connectedness.

**Recommendation.** Present `topologyR` as a **topological validity checker** for continuity assumptions in econometrics, neuroscience, and climate time-series. Position it as **complementary** to PH-based stacks: simpler, more interpretable for **discontinuity governance**; narrower in scope for higher-order structure.


# Directed Topology and Temporal Irreversibility (v0.2.0)

## Directed Visibility Graphs

Time series are inherently directional: time flows from past to future. The undirected visibility graph discards this information. Version 0.2.0 introduces directed visibility graphs via `directed = TRUE`, producing:

- **Forward adjacency** (`out_adjacency`): $N^+[v] = \{w : v \to w\}$ --- later-in-time neighbors visible from $v$.
- **Backward adjacency** (`in_adjacency`): $N^-[v] = \{w : w \to v\}$ --- earlier-in-time neighbors that can see $v$.

By construction, all edges satisfy $\text{from} < \text{to}$ (the directed graph is a DAG with the time index as topological order).

## Three Directed Topologies

### Forward Nada Topology $\tau^+$

Passing `out_adjacency` to `generate_topology()` produces the forward Nada topology. The subbase is $\{N^+[v] = \{v\} \cup \{w : v \to w\}\}$, and the engine computes the intersection/union closure as usual.

### Backward Nada Topology $\tau^-$

Passing `in_adjacency` to `generate_topology()` produces the backward Nada topology. The subbase is $\{N^-[v] = \{v\} \cup \{w : w \to v\}\}$.

### Alexandrov Topology $\tau_A$

The **Alexandrov topology** is the topology whose open sets are exactly the upsets of the reachability relation of the digraph. For each vertex $v$, its minimal open set is the set of all vertices reachable from $v$ via directed paths (including $v$ itself). For index-ordered DAGs (the visibility-graph case) these upsets are computed by reverse-order bitset propagation in $O(nm/64)$ time; since v0.3.0 arbitrary digraphs are handled by computing on the Tarjan condensation and expanding back (see *What changed in v0.3.0*).

**Constancy on visibility graphs (v0.3.0, documented).** For any visibility graph the digraph contains every edge $i \to i+1$, reachability is the total order, and $\tau_A$ is the same chain of upsets for *every* series. The Alexandrov branch is informative for general digraphs; on visibility graphs it is a property of the graph class.

**Key theorem** (proven for the implementation): the upsets of a relation $R$ and its transitive closure $R^*$ are identical. This means using the direct preorder (without explicit transitive closure) produces exactly the same Alexandrov topology as the full reachability relation.

### Resolution Hierarchy

The Alexandrov base is always a subset of the Nada base: $\tau_A \subseteq \tau^+_{\text{Nada}}$. This is because the Nada intersection closure generates sets that are not upsets. Concrete example for the path $1 \to 2 \to 3$:

- Nada base: $\{\{1,2\}, \{2,3\}, \{3\}, \{2\}\}$ (4 elements --- $\{2\} = \{1,2\} \cap \{2,3\}$ is not an upset)
- Alexandrov base: $\{\{1,2,3\}, \{2,3\}, \{3\}\}$ (3 elements)

The difference $|\mathcal{B}_{\text{Nada}}| - |\mathcal{B}_A|$ quantifies how much additional topological structure the Nada intersection/union closure captures beyond pure order structure.

## Bitopological Spaces (Kelly, 1963)

The pair $(X, \tau^+, \tau^-)$ forms a **bitopological space**. The divergence between $\tau^+$ and $\tau^-$ quantifies temporal irreversibility:

- In a **reversible** process (symmetric dynamics), $\tau^+ \cong \tau^-$: similar component counts, base sizes, and connectivity.
- In an **irreversible** process (*e.g.*, asymmetric business cycles with gradual expansions and abrupt contractions), $\tau^+$ and $\tau^-$ diverge.

### Irreversibility Indices

| Index | Formula | Interpretation |
|:------|:--------|:---------------|
| Component irreversibility | $\dfrac{\left\vert C^+ - C^- \right\vert}{\max(C^+, C^-)}$ | 0 = same component counts; 1 = maximally asymmetric. A *coarse* reading: two partitions can differ while their counts agree. |
| Asymmetry direction | $C^- - C^+$ | Positive: $\tau^+$ more connected (fewer components) |

> **Why there is no base-size index (v0.3.0).** The base irreversibility of earlier versions, $\left\vert B^+ - B^- \right\vert / \max(B^+, B^-)$, is **identically zero by a theorem**: $\{N^+[v]\}$ and $\{N^-[v]\}$ are the rows and columns of the reflexive closure of the visibility relation, their non-empty intersection families are the intents and extents of that formal context, and the Galois connection makes those equinumerous (Ganter & Wille, 1999; Birkhoff, 1940). The result holds for *any* binary relation. The two base sizes are still reported -- each is informative on its own -- but their normalized difference measures nothing, so it is no longer offered as an instrument. The only exception is a truncated closure (`base_complete = FALSE`), where the reported sizes are not comparable.

### Irreversibility Prediction

For time series with **asymmetric dynamics** (*e.g.*, gradual GDP expansions followed by abrupt recessions), the forward topology $\tau^+$ should be **more connected** than $\tau^-$. This is because forward visibility during gradual rises encounters fewer obstructions than backward visibility after abrupt drops. This yields $C^+ < C^-$ and asymmetry direction > 0.

### Pairwise Connectedness

A bitopological space $(X, \tau^+, \tau^-)$ is **pairwise disconnected** (Kelly, 1963) if there exists a proper non-empty subset $A \subset X$ that is simultaneously $\tau^+$ -open and whose complement $X \setminus A$ is $\tau^-$ -open. This is checked by iterating over all $\tau^+$ open sets and testing whether their complement is $\tau^-$ -open. Requires full enumeration of both topologies.


# Scope and Typical Use Cases

- **Economic time series**: detect connectivity regimes and structural transitions. Identify regime changes as topological component boundaries. Validate whether global trend models or regime-switching models are appropriate.
- **Signal/biological data**: neighborhood graphs and coverage checks for sensor streams, EEG signals, and biological sequences.
- **Didactic use**: concrete, programmable examples of bases, subbases, induced topologies, visibility graphs, and the specialization preorder.


# Design Principles

- **Correctness first**: closed neighborhoods $N[v]$; fixed-point closure for both intersections and unions; exact connectivity via specialization preorder; axiom verification available.
- **Base as primary object**: connectivity is determined from the base alone, without requiring exponentially large topology enumeration. Topology enumeration is optional.
- **Transparency**: each step is a function with clear inputs/outputs. The pipeline decomposes cleanly: series $\to$ graph $\to$ subbase $\to$ base $\to$ connectivity.
- **Parameter freedom**: visibility graphs eliminate threshold dependence. Legacy threshold functions retained for comparison.
- **Scalability**: C++ backend with bitset representation, template dispatch, and OpenMP support. Safety limits prevent unbounded computation.
- **Explorability**: compare HVG vs NVG; compare graph-theoretic vs threshold-based results; inspect component structure.


# Technical Approach

## Theoretical Background

### Topological Spaces

A topology on a set $X$ is a collection $\tau$ of subsets of $X$ satisfying (Kolmogórov & Fomin, 1978, p. 90):

1. $\emptyset \in \tau$ and $X \in \tau$.
2. $\tau$ is closed under arbitrary unions.
3. $\tau$ is closed under finite intersections.

The pair $(X, \tau)$ is a topological space. A **base** $\mathcal{B}$ is a collection of open sets such that every open set is a union of base elements (Kolmogórov & Fomin, 1978, p. 93). A **subbase** $\mathcal{S}$ is a collection whose finite intersections form a base (Kelley, 1955, p. 61).

A space is **connected** if and only if the only clopen subsets are $\emptyset$ and $X$ (Kelley, 1955, p. 67). **Connected components** are maximal connected subsets.

### The Specialization Preorder

For finite topological spaces (McCord, 1966; Stong, 1966): define $S(x) = \{B \in \mathcal{B} : x \in B\}$ for each $x \in X$. The specialization preorder is $x \leq y$ iff $S(x) \subseteq S(y)$. Two elements are comparable if $S(x) \subseteq S(y)$ or $S(y) \subseteq S(x)$.

**Theorem.** The connected components of the comparability graph coincide exactly with the topological connected components.

## Visibility Graphs

### Horizontal Visibility Graph (HVG)

Two observations $(t_a, y_a)$ and $(t_b, y_b)$ with $t_a < t_b$ are connected if every intermediate $(t_c, y_c)$ satisfies $y_c < \min(y_a, y_b)$ (Luque et al., 2009). $O(n)$ stack-based algorithm.

### Natural Visibility Graph (NVG)

Two observations are connected if every intermediate point lies below the line of sight between them: $y_c < y_a + (y_b - y_a) \cdot \frac{t_c - t_a}{t_b - t_a}$ (Lacasa et al., 2008). $O(n \log n)$ divide-and-conquer. Superset of HVG.

## The Nada et al. (2018) Algorithm

**Input:** Graph $G = (V, E)$.

**Output:** Topology $\tau$ on $V$.

1. For each $v \in V$, compute $N[v] = \{v\} \cup \{u : (v,u) \in E\}$.
2. Subbase $\mathcal{S} = \{N[v] : v \in V\}$.
3. Base $\mathcal{B}$ = fixed-point closure of $\mathcal{S}$ under finite intersections (wavefront propagation).
4. Topology $\tau$ = fixed-point closure of $\mathcal{B}$ under arbitrary unions, plus $\emptyset$ (wavefront propagation). Optional.

## C++ Backend Architecture

- **Shared bitset infrastructure** (`bitset_ops.h`): templatized `BitOps<W>`, `FlatVec<W>`, `FlatHash<W>`, plus runtime-W equivalents (`rtops`, `RtVec`, `RtHash`). Shared between the Nada engine (`topology_engine.cpp`) and Alexandrov engine (`alexandrov_engine.cpp`).
- **Bitset representation**: each subset encoded as $W = \lceil n/64 \rceil$ unsigned 64-bit words.
- **Template dispatch**: `engine_impl<1>` ($n \leq 64$), `engine_impl<2>` ($n \leq 128$), `engine_impl<3>` ($n \leq 192$) --- zero loop overhead. Runtime fallback for $W > 3$.
- **FlatHash**: open-addressing hash set with splitmix64 hashing and 0.7 load factor.
- **FlatVec**: contiguous bitset storage for cache-friendly access.
- **Alexandrov engine**: reverse-order bitset propagation for $O(nm/64)$ reachability computation. Shares the same template dispatch as the Nada engine.
- **OpenMP**: `$(SHLIB_OPENMP_CXXFLAGS)` in Makevars, `#ifdef _OPENMP` guards.

## Complexities

| Operation | Complexity |
|:----------|:-----------|
| HVG construction | $\mathcal{O}(n)$ |
| NVG construction | $\mathcal{O}(n \log n)$ expected |
| Base closure (intersections) | $\mathcal{O}\left(\left\vert \mathcal{B} \right\vert^2 \cdot W\right)$ per iteration |
| Connectivity (preorder) | $\mathcal{O}(n^2 \cdot W_{\text{base}})$ |
| Topology enumeration (unions) | $\mathcal{O}\left(\left\vert \tau \right\vert^2 \cdot W\right)$ per iteration |
| Alexandrov reachability | $\mathcal{O}\left(\dfrac{n \cdot m}{64}\right)$ where $m$ = edges |
| Bitopological analysis | $3 \times$ Nada et al. engine + $1 \times$ Alexandrov engine |

## API at a Glance

### Graph Construction

| Function | Purpose | Notes |
|:---------|:--------|:------|
| `horizontal_visibility_graph(series, directed)` | HVG from time series | $O(n)$, parameter-free. `directed=TRUE` adds `out_adjacency`/`in_adjacency`. |
| `natural_visibility_graph(series, directed)` | NVG from time series | $O(n \log n)$, superset of HVG. Same `directed` option. |

### Topology Generation

| Function | Purpose | Notes |
|:---------|:--------|:------|
| `generate_topology(adjacency, n_elements, ...)` | Nada pipeline: subbase $\to$ base $\to$ connectivity $\to$ topology | Central function. C++ backend. Works with undirected, forward, or backward adjacency. |
| `generate_alexandrov_topology(out_adjacency, n_elements, ...)` | Alexandrov topology from reachability upsets | C++ backend. $O(nm/64)$. Base = upsets (no iteration needed). |
| `generate_bitopology(series, graph_type, ...)` | Complete bitopological analysis pipeline | Builds directed graph, computes $\tau$, $\tau^+$, $\tau^-$, $\tau_A$, and invariants. |
| `bitopology_invariants(forward, backward, n_elements, ...)` | Compute irreversibility indices from pre-computed topologies | Component/base asymmetry, pairwise connectedness, resolution gain. |

**Parameters of `generate_topology`:**

| Parameter | Default | Description |
|:----------|:--------|:------------|
| `adjacency` | (required) | Adjacency list from visibility graph |
| `n_elements` | (required) | Number of elements |
| `max_open_sets` | 1,000,000 | Safety limit for topology enumeration. 0 = skip. |
| `max_base_sets` | 100,000 | Safety limit for intersection closure |
| `check_connected` | `TRUE` | Compute exact connectivity |
| `verify_axioms` | `FALSE` | Verify topology axioms |

**Return fields:**

| Field | Type | Description |
|:------|:-----|:------------|
| `subbase` | list | Closed neighborhoods |
| `base` | list | Intersection closure |
| `base_complete` | logical | Did closure finish within limit? |
| `connected` | logical | Exact topological connectivity |
| `components` | list | Exact connected components |
| `topology` | list or NULL | Open sets (if enumerated) |
| `n_open_sets` | integer or NA | Count of open sets |
| `complete` | logical | Did enumeration finish? |
| `iterations_base` | integer | Wavefront iterations (intersections) |
| `iterations_topo` | integer | Wavefront iterations (unions) |
| `axioms_ok` | logical | Axiom check result (if requested) |

**Parameters of `generate_alexandrov_topology`:**

| Parameter | Default | Description |
|:----------|:--------|:------------|
| `out_adjacency` | (required) | Successor adjacency list. Any digraph (v0.3.0); typically a directed visibility graph. |
| `n_elements` | (required) | Number of elements |
| `max_open_sets` | 0 | Safety limit for topology enumeration. 0 = skip. |
| `check_connected` | `TRUE` | Compute exact connectivity |
| `verify_axioms` | `FALSE` | Verify topology axioms |
| `expect` | `"any"` | v0.3.0. `"any"` dispatches to the right regime; `"index_ordered_dag"` *verifies* the strict visibility contract ($O(m)$) and errors, naming the offending edge, if it does not hold. |

**Additional return fields of `generate_alexandrov_topology` (v0.3.0):**

| Field | Type | Description |
|:------|:-----|:------------|
| `input_index_ordered` | logical | Every edge went from a lower to a higher index (the strict visibility case; bit-identical to 0.2.0). |
| `input_acyclic` | logical | The input had no directed cycle. |
| `collapsed_classes` | list | Non-trivial strongly connected components: classes of topologically indistinguishable vertices. `list()` when none. A finding about the system, not an error. |

**Parameters of `generate_bitopology`:**

| Parameter | Default | Description |
|:----------|:--------|:------------|
| `series` | (required) | Numeric time series vector |
| `graph_type` | `"hvg"` | `"hvg"` or `"nvg"` |
| `max_open_sets` | 0 | Safety limit per topology. Required for pairwise connectedness. |
| `max_base_sets` | 100,000 | Safety limit for Nada intersection closure |
| `alexandrov` | `TRUE` | Whether to also compute $\tau_A$ |

**Return fields of `generate_bitopology`:**

| Field | Type | Description |
|:------|:-----|:------------|
| `graph` | list | Directed visibility graph with `adjacency`, `out_adjacency`, `in_adjacency` |
| `undirected` | list | Undirected Nada topology $\tau$ |
| `forward` | list | Forward Nada topology $\tau^+$ |
| `backward` | list | Backward Nada topology $\tau^-$ |
| `alexandrov` | list or NULL | Alexandrov topology $\tau_A$ |
| `invariants` | list | Bitopological invariants (see `bitopology_invariants`) |

**Return fields of `bitopology_invariants`:**

| Field | Type | Description |
|:------|:-----|:------------|
| `forward_components` | integer | Components in $\tau^+$ |
| `backward_components` | integer | Components in $\tau^-$ |
| `forward_connected` | logical | Whether $\tau^+$ is connected |
| `backward_connected` | logical | Whether $\tau^-$ is connected |
| `forward_base_size` | integer | Base elements in $\tau^+$ |
| `backward_base_size` | integer | Base elements in $\tau^-$ |
| `irreversibility_components` | numeric | $\dfrac{\left\vert C^+ - C^- \right\vert}{\max(C^+, C^-)}$ (coarse count comparison) |
| `asymmetry_direction` | integer | $C^- - C^+$ (positive = forward more connected) |
| `pairwise` | list | Pairwise connectedness (Kelly, 1963). Requires enumeration. |
| `resolution` | list or NULL | Alexandrov vs Nada comparison (if $\tau_A$ provided) |
| `undirected_info` | list or NULL | Undirected topology summary (if provided) |

### Connectivity Functions

| Function | Method | Status |
|:---------|:-------|:-------|
| Specialization preorder (via `generate_topology`) | BFS on comparability graph of $S(x)$ | **Exact.** Recommended. |
| `is_topology_connected_exact(topology, n)` | Complement/clopen check | **Exact.** Requires full enumeration. |
| `is_topology_connected(topology)` | Undirected DFS | **Legacy approximation.** Necessary but not sufficient. |
| `is_topology_connected2(topology)` | Directed DFS | **Legacy approximation.** Necessary but not sufficient. |
| `is_topology_connected_manual(topology)` | Coverage check | **Legacy approximation.** Always true; uninformative. |

### Threshold-Based Functions (Legacy)

| Function | Purpose |
|:---------|:--------|
| `calculate_thresholds(data)` | Five threshold heuristics (mean_diff, median_diff, sd, iqr, dbscan) |
| `calculate_topology(data, threshold)` | Base size for a given threshold |
| `visualize_topology_thresholds(data)` | Compare threshold methods with plots |
| `analyze_topology_factors(data, factors)` | IQR factor sensitivity analysis |

### Special Topologies

| Function | Purpose |
|:---------|:--------|
| `simplest_topology(data)` | Discrete topology (singletons, maximally disconnected) |
| `complete_topology(data)` | Complete-graph topology (indiscrete with $N[v]$, always connected) |

## End-to-End Example: Bitopological Irreversibility Analysis

```r
library(topologyR)

# Time series with asymmetric dynamics
series <- as.numeric(your_data$variable)

# Complete bitopological analysis (one function call)
bt <- generate_bitopology(series, graph_type = "hvg")

# --- Irreversibility diagnostics ---
inv <- bt$invariants
cat("Forward components (τ+):", inv$forward_components, "\n")
cat("Backward components (τ-):", inv$backward_components, "\n")
cat("Irreversibility (components):", inv$irreversibility_components, "\n")
cat("Asymmetry direction:", inv$asymmetry_direction, "\n")
# Positive asymmetry_direction = forward more connected (fewer components)

# --- Resolution hierarchy ---
if (!is.null(inv$resolution)) {
  cat("Alexandrov base size:", inv$resolution$alexandrov_base_size, "\n")
  cat("Nada forward base gain:", inv$resolution$nada_forward_base_gain, "\n")
  cat("Nada backward base gain:", inv$resolution$nada_backward_base_gain, "\n")
}

# --- Pairwise connectedness (requires enumeration) ---
bt_enum <- generate_bitopology(series[1:20], max_open_sets = 100000L)
if (!is.na(bt_enum$invariants$pairwise$pairwise_connected)) {
  cat("Pairwise connected:", bt_enum$invariants$pairwise$pairwise_connected, "\n")
}
```

## End-to-End Example: Connectivity Decision

```r
library(topologyR)

# Time series
series <- as.numeric(your_data$variable)

# 1. Construct visibility graph
nvg <- natural_visibility_graph(series)

# 2. Generate topology, connectivity only (skip enumeration)
topo <- generate_topology(
  adjacency       = nvg$adjacency,
  n_elements      = nvg$n,
  max_open_sets   = 0L,
  check_connected = TRUE
)

# 3. Decision
if (topo$connected) {
  message("Connected: global continuous methods are supported.")
  # e.g., splines, kriging, global trend models
} else {
  message("Disconnected: segment-wise methods required.")
  cat("Components:", length(topo$components), "\n")
  # Inspect component structure
  for (ci in seq_along(topo$components)) {
    idx <- sort(topo$components[[ci]])
    cat("  C", ci, " (n=", length(idx), "): ",
        paste(range(idx), collapse="-"), "\n", sep="")
  }
  # Impute/model per component
}
```

## Metrics and Diagnostics

- **Base size**: proxy for topological complexity/fineness.
- **Base completeness** (`base_complete`): whether intersection closure reached fixed point.
- **Number of connected components**: exact topological fragmentation.
- **Component membership**: which observations belong to which regime.
- **Topology size** (`n_open_sets`): total number of open sets (if enumerated).
- **Axiom verification** (`axioms_ok`): independent check that the generated topology satisfies the axioms.
- **Irreversibility index** (v0.2.0; base-based variant retired in v0.3.0 by theorem): component-count asymmetry between $\tau^+$ and $\tau^-$.
- **Asymmetry direction** (v0.2.0): sign indicates whether forward or backward is more connected.
- **Resolution gain** (v0.2.0): $|\mathcal{B}_{\text{Nada}}| - |\mathcal{B}_A|$, how much the Nada closure adds beyond Alexandrov.
- **Pairwise connectedness** (v0.2.0): Kelly (1963) bitopological connectedness (requires enumeration).


# Installation

From GitHub:

```r
# install.packages("devtools")
devtools::install_github("IsadoreNabi/topologyR")
```

From source:

```r
install.packages("path/to/topologyR", repos = NULL, type = "source")
```

**Requirements:** R $\geq$ 4.0.0, Rcpp, ggplot2. On Windows: Rtools (matching your R version).


# Quick Start

```r
library(topologyR)

# --- Parameter-free path (recommended) ---

# Small example
series <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3)
nvg <- natural_visibility_graph(series)
topo <- generate_topology(nvg$adjacency, nvg$n, max_open_sets = 0L)
cat("Connected:", topo$connected, "\n")
cat("Components:", length(topo$components), "\n")

# Compare HVG vs NVG
hvg <- horizontal_visibility_graph(series)
topo_hvg <- generate_topology(hvg$adjacency, hvg$n, max_open_sets = 0L)
cat("HVG components:", length(topo_hvg$components), "\n")
cat("NVG components:", length(topo$components), "\n")

# --- Directed / bitopological path (v0.2.0) ---

# Directed visibility graph
gd <- horizontal_visibility_graph(series, directed = TRUE)
cat("Forward neighbors of obs 1:", gd$out_adjacency[[1]], "\n")

# Complete bitopological analysis
bt <- generate_bitopology(series)
cat("Irreversibility:", bt$invariants$irreversibility_components, "\n")
cat("Asymmetry direction:", bt$invariants$asymmetry_direction, "\n")

# Alexandrov topology
alex <- generate_alexandrov_topology(gd$out_adjacency, gd$n)
cat("Alexandrov base size:", length(alex$base), "\n")

# --- Threshold-based path (legacy, for comparison) ---

ths <- calculate_thresholds(series)
res <- analyze_topology_factors(series, factors = c(1, 2, 4, 8, 16))
viz <- visualize_topology_thresholds(series)

# --- Special topologies ---

st <- simplest_topology(series)    # discrete (maximally disconnected)
ct <- complete_topology(series[1:6])  # indiscrete (always connected)
```


# Real-World Impact

- **Economics**: detect regime connectivity in growth/inflation sequences; identify structural transitions as component boundaries; validate whether global trend models or regime-switching models are appropriate. Application to US GDP quarterly data (n=129, 1992--2024) identified 6 topological components corresponding to distinct macroeconomic regimes.
- **Engineering/IoT**: detect structural fragmentation vs. cohesion in sensor streams.
- **Education**: concrete, programmable examples of bases, subbases, induced topologies, visibility graphs, and the specialization preorder.
- **Neuroscience/Climatology**: determine whether pre/post-intervention data form a continuum; identify structural ruptures from extreme events.


# Documentation

- **User manual** (EN): included in `inst/manuals/user_manual.Rmd` (comprehensive: theory, algorithms, implementation, function reference, workflows).
- Function-level help via `?function_name` after installation.
- This Wiki.


# Contributing

Contributions are welcome (bug fixes, docs, new graph construction methods, performance improvements). Please open issues/pull requests on GitHub.


# Citation

If you use `topologyR` in your research/software, please cite the repository release. Example (BibTeX):

```bibtex
@software{gomez2025topologyR,
  author   = {Gómez Julián, José Mauricio},
  title    = {{topologyR}: Topological Connectivity Analysis for Numeric Data},
  year     = {2025},
  version  = {0.3.0},
  url      = {https://github.com/IsadoreNabi/topologyR},
  urldate  = {2025-04-04}
}
```


# License and Author

**LICENSE:** MIT License --- see LICENSE in the repository.

**AUTHOR:** José Mauricio Gómez Julián.


# Roadmap and Quality Assurance

## Roadmap

- Adapters to TDAstats/GUDHI for hybrid workflows (topologyR as pre-test, persistent homology for multi-scale analysis).
- Additional graph construction methods (weighted visibility graphs).
- Segment-wise analysis helpers (automatic imputation per connected component).
- Higher-order bitopological invariants (*e.g.*, separation axioms beyond pairwise connectedness).
- `pkgdown` site.

## Quality Assurance

- `testthat` suite with 1,465 assertions covering visibility graphs, topology generation, connectivity, threshold functions, directed topology, Alexandrov topology, bitopological analysis, and input validation -- including (v0.3.0) three gate batteries with referents external to the engine: stored 0.2.0 goldens on 64 real visibility graphs (bit identity of the strict regime), a pure-R Warshall closure (permuted DAGs and cyclic digraphs, where the tests also demonstrate the raw pre-0.3.0 motor disagreeing with the truth), and hand-built condensations; plus property tests for the intents-extents theorem and the Alexandrov chain constancy.
- `R CMD check --as-cran` (v0.3.0, Fedora 44, R 4.6): 0 errors, 0 warnings; one NOTE about non-portable compiler flags injected by the distribution's system toolchain, none of which is set by the package's Makevars.
- C++17; CRAN-compliant Makevars (builds with Rtools/GCC on Windows and GCC on Linux).
- Axiom verification available via `verify_axioms = TRUE`.


# References

Alexandrov, P. (1937). Diskrete Räume. *Matematicheskii Sbornik*, 2(44), 501--519.

El Atik, A. E. F., Nasef, A. A., & Azzam, A. A. (2020). Rough approximation of a topological space using graphs. *International Journal of Biomathematics, 13*(3), 2050025.

Kelly, J. C. (1963). Bitopological spaces. *Proceedings of the London Mathematical Society*, 3(1), 71--89.

Kelley, J. L. (1955). *Topología General*. Editorial Universitaria de Buenos Aires.

Kolmogórov, A. N., & Fomin, S. V. (1978). *Elementos de la Teoría de Funciones y del Análisis Funcional*. Editorial MIR.

Lacasa, L., & Toral, R. (2010). Description of stochastic and chaotic series using visibility graphs. *Physical Review E*, 82(3), 036120.

Lacasa, L., Luque, B., Ballesteros, F., Luque, J., & Nuno, J. C. (2008). From time series to complex networks: The visibility graph. *Proceedings of the National Academy of Sciences, 105*(13), 4972--4975.

Luque, B., Lacasa, L., Ballesteros, F., & Luque, J. (2009). Horizontal visibility graphs: Exact results for random time series. *Physical Review E, 80*(4), 046103.

McCord, M. C. (1966). Singular homology groups and homotopy groups of finite topological spaces. *Duke Mathematical Journal, 33*(3), 465--474.

Nada, S., El Atik, A. E. F., & Atef, M. (2018). New types of topological structures via graphs. *Mathematical Methods in the Applied Sciences, 41*(15), 5801--5810.

Otter, N., Porter, M. A., Tillmann, U., Grindrod, P., & Harrington, H. A. (2017). A roadmap for the computation of persistent homology. *EPJ Data Science, 6*, 17.

Stong, R. E. (1966). Finite topological spaces. *Transactions of the American Mathematical Society, 123*(2), 325--340.

Trudeau, R. J. (1993). *Introduction to Graph Theory*. Dover Publications.

Wadhwa, R. R., Williamson, D. F. K., Dhawan, A., & Scott, J. G. (2018). TDAstats: R pipeline for computing persistent homology in topological data analysis. *Journal of Open Source Software, 3*(28), 860.

Alvarado, E., Beckelhymer, D., Dorrington, J., Lam, T., Majhi, S., Noory, J., Sánchez Muniz, M., & Strømmen, K. (2025). *Detecting the Indian Monsoon using Topological Data Analysis* (arXiv:2504.01022).

Bauer, U. (2021). Ripser: Efficient computation of Vietoris--Rips persistence barcodes. *Journal of Applied and Computational Topology, 5*(3), 391--423.

Gidea, M. (2017). *Topological data analysis of financial time series* (arXiv:1703.04385).

Guo, H., et al. (2020). Empirical study of financial crises based on topological data analysis. *Physica A: Statistical Mechanics and its Applications, 551*, 124198.

Maria, C., Boissonnat, J.-D., Glisse, M., & Yvinec, M. (2014). The GUDHI library: Simplicial complexes and persistent homology. In H. Hong & C. Yap (Eds.), *Mathematical Software -- ICMS 2014* (pp. 167--174). Springer.
