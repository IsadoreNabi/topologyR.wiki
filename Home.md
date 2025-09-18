# Extended Description for topologyR Package

## 1. Overview

topologyR is an R package for constructing and analyzing **topological structures** from numeric data (with emphasis on time series) and assessing their **connectivity**. The toolkit builds subbases and bases, derives full topologies, and offers multiple connectivity checks plus threshold exploration utilities. It targets research and applied analysis where structure among observations matters (e.g., economic cycles, sensor signals, biological sequences).

> **Value Proposition.** *topologyR* provides a reproducible, topology-first workflow to decide whether a numeric time series should be modeled with **global continuous** methods or **segmented/discontinuous** methods.
> **Decision Rule (Topological Guardrail).**
> – If the induced topology is **connected**, global continuous methods (e.g., splines/kriging) are **supported**.
> – If it is **disconnected**, global continuity is **not supported**; segment-wise imputation/modeling is required.

## 2. The Problem

Analysts often need to reason about relationships among observations—not only pairwise similarity, but **neighborhood structure** and **coverage**—to answer questions like: *Are observations jointly connected under a tolerance rule? How fine or coarse is the induced topology?* Traditional clustering or distance-only diagnostics overlook the algebra of open sets and bases that define a topology. A practical, programmable workflow is needed to:

* Build subbases and bases from numeric data under tunable thresholds
* Generate the induced topology and quantify its complexity
* Check (directed/undirected) connectivity with graph-inspired procedures
* Explore how threshold choices change the structure

## 3. The Solution

topologyR delivers a principled pipeline:

1. **Neighborhood construction** from a numeric vector under a given threshold (e.g., IQR-based).
2. **Base generation** by intersecting neighborhoods, including empty and full sets for correctness.
3. **Topology derivation** from the base.
4. **Connectivity analysis** via undirected, directed, and manual coverage checks.
5. **Threshold & factor exploration** (IQR factors, alternative heuristics, DBSCAN-inspired spacing) with tabular summaries and visualizations.

## 4. Key Innovation

* Provides a **reproducible topology-building workflow** with explicit subbase/base computation.
* Offers **complementary connectivity tests**: undirected DFS, directed DFS, and manual coverage.
* Includes **robust threshold heuristics** (mean/median adjacent distances, SD, IQR/factor, DBSCAN-like) and a **factor sweep** utility to balance fineness vs. tractability.

### 4.1. TopologyR: Revealing Topological Invariants for Mathematical Validation of Imputation Methods

#### 4.1.1. Introduction: The Fundamental Problem

In sequential data analysis, we constantly face a methodological paradox: we apply imputation techniques based on continuity assumptions without first verifying whether these assumptions are mathematically valid. This practice constitutes one of the most widespread methodological errors in econometrics, neuroscience, and climatology. The topologyR package solves this fundamental problem by revealing topological invariants from local metric structures to infer global systemic properties.

#### 4.1.2. Conceptual Foundations

##### 4.1.2.1. The Nature of the Problem
Sequential numerical data—such as economic time series, neural signals, or climate records—contain local metric information (distances between consecutive points) but conceal fundamental global properties:
•	Systemic connectivity: Does the system constitute a coherent unit or is it fragmented into disjoint components?
•	Structural complexity: What is the degree of intricacy in neighborhood relationships?
•	Breakpoints: Where and when do structural disconnections occur that invalidate continuity?

These properties are not evident from the traditional metric perspective, yet they are determinant for the validity of any subsequent analysis method.

##### 4.1.2.2. The Topological Solution

The topologyR package addresses this problem through topological elevation of one-dimensional data. This process systematically transforms:

1.	**Metric proximity** → Neighborhood relations: Numerical distances become qualitative closeness relationships

2.	**Neighborhood construction** → Topological subbase: Local environments generate the fundamental structure

3.	**Intersections and unions** → Base and complete topology: Set operations reveal the global structure

4.	**Connectivity analysis** → Topological invariants: Mathematical characterization determines systemic properties

#### 4.1.3. The Theoretical Framework: Connectivity and Methodological Validity

The revelation of topological structure has a fundamental consequence: it determines which family of imputation methods is mathematically valid for the analyzed dataset.

##### 4.1.3.1. Case I: Connected Topology

When topological analysis reveals connectivity, **is consistent with a single underlying continuous process (given adequate sampling and noise levels)**. The methodological implications are profound:

###### 4.1.3.1.1. Valid methods:

•	Linear and polynomial interpolation

•	Cubic splines

•	Kriging and geostatistical methods

•	Moving average imputation

•	Continuous kernel-based methods

Topological connectivity provides rigorous mathematical justification for assuming global continuity in the system.

##### 4.1.3.2. Case II: Disconnected Topology

When topology reveals disjoint components, no single continuous function exists that connects the entire system. This fundamentally invalidates global continuous methods.

###### 4.1.3.2.1. Required methods:

•	Independent imputation by connected component

•	Regime-switching models

•	Conditional imputation by segment

•	Hot-deck restricted to each component

•	Finite mixture models

Applying global continuous methods in this case constitutes a fundamental methodological error: assuming continuity where it cannot mathematically exist.

#### 4.1.4. The Critical Distinction: Global vs Local Properties

The validity of imputation methods is not absolute, but depends on the type of properties sought to be analyzed in the data.

##### 4.1.4.1. Global Properties

Global properties depend on the relationship between all points in the dataset and require topological connectivity for valid analysis.

**In Econometrics:**

•	Complete period mean

•	Secular trend and long-term slope

•	Systemic volatility

•	Complete economic cycles

•	Cointegration relationships

•	Long memory (Hurst exponent)

**In Neuroscience:**

•	Total inter-hemispheric coherence

•	Global neural network synchronization

•	Sustained brain states

**In Climatology:**

•	Centennial warming trends

•	Global circulation patterns

•	Climate teleconnections

For these properties, a disconnected topology invalidates any global continuous imputation.

##### 4.1.4.2. Local Properties

Local properties only depend on restricted neighborhoods and can be validly analyzed within each connected component, regardless of global connectivity.

**Cross-domain examples:**

•	Instantaneous volatility in small windows

•	Local derivatives and point-to-point rates of change

•	Clusters and groupings in specific segments

•	Low-order autocorrelation (AR(1), AR(2))

•	Local inflection points

•	Spectral density in short segments

#### 4.1.5. Critical Applications by Domain

##### 4.1.5.1. Econometrics

Detection of topological disconnections is crucial for identifying structural crises that invalidate general equilibrium models. A financial crisis can create a discontinuity that makes it mathematically invalid to calculate trends that cross the breakpoint.

##### 4.1.5.2. Medicine and Neuroscience

Medical interventions frequently generate topological discontinuities. Determining whether pre- and post-intervention data form a continuum is essential for the validity of longitudinal analyses.

##### 4.1.5.2. Climatology

Extreme events can break the continuity of the climate system. Topological identification of these ruptures is fundamental to avoid erroneously extrapolating trends across regime changes.

#### 4.1.6. The Fundamental Decision Rule

The topologyR package establishes a clear and mathematically grounded decision rule:

1.	For global properties: Topological connectivity is a necessary condition for the validity of continuous methods

2.	For local properties: Continuous methods are valid within each connected component, regardless of global connectivity

3.	For mixed analyses: Explicit segmentation is required - discontinuous methods for global aspects (if disconnected), local continuous methods for each component

#### 4.1.7. Conclusions On The Fundamental Contribution

The topologyR package solves a fundamental methodological problem by providing rigorous mathematical justification for choosing between continuous versus discontinuous imputation methods. Without this prior analysis, the application of imputation methods is essentially arbitrary and potentially invalid.

The central contribution is not merely technical, but epistemological: it transforms data imputation from a heuristic exercise into a mathematically grounded procedure. By revealing the underlying topological structure, the package eliminates arbitrariness in crucial methodological decisions, ensuring that continuity assumptions—omnipresent in modern quantitative analysis—have mathematical validity before being applied.

This a priori determination of methodological validity is especially critical in contexts where imputation errors can have significant consequences: econometric models for monetary policy, biomedical signal analysis for diagnosis, or climate projections for environmental adaptation. The topologyR package not only detects when our usual methods fail, but provides the mathematical framework to choose the correct alternatives.

#### 4.1.8. Brief Comparison: Positioning vs General-Purpose TDA

| Stack                                  | Scope                                     | Multi-scale PH | Higher β | Decision rule for imputation                   |
| -------------------------------------- | ----------------------------------------- | -------------: | -------: | ---------------------------------------------- |
| **topologyR**                          | 1D series, β₀ (connectedness), thresholds |        Limited |        ✗ | **✓ Explicit (connected ⇒ global continuous)** |
| GUDHI / Ripser / TDAstats / scikit-TDA | General TDA                               |          **✓** |    **✓** | ✗ (analyst-driven)                             |

#### 4.1.9. Limitations and risks

1. **Parameter sensitivity.** Conclusions hinge on threshold choices for neighborhood construction; poor calibration may cause false connectivity or spurious fragmentation. The documentation mitigates this via grid checks (IQR-based multiples), but the choice remains empirical.

2. **Sampling and noise.** Sparse sampling may mimic disconnection; minor overlaps may mimic connection. Thus, connected ⇒ continuous should be treated as **prima facie**, not absolute.

3. **Expressivity.** The approach emphasizes **β₀** only. It will not capture higher-order patterns detectable via β₁/β₂ persistence (Otter et al., 2017).

4. **Scalability.** Exhaustive neighborhood/base construction can be \(O(n^2)\); documentation recommends down-sampling/heuristics beyond moderate \(n\).

#### 4.1.10. Global Conclusions and Practical Guidance

- **Claim scope.** *topologyR* is **not** a replacement for full TDA pipelines; it **is** a **focused, decision-oriented** diagnostic for **global continuity** vs **discontinuity** in 1D series.

- **When it is state-of-the-art (practical).** In **pre-model governance** of time-series workflows where a **binary decision** determines the validity of global continuous imputations or trend modeling, *topologyR*’s connectedness rule is **actionable and rigorous**—a **novel contribution** in applied R tooling.

- **When to complement with PH.** For **early-warning**, **precursor detection**, or **multi-channel** structure, integrate *topologyR* (pre-test) with **persistent homology** (Ripser/GUDHI/TDAstats/scikit-TDA) to capture **subtle multi-scale features** that do not break global connectedness.

- **Recommendation.** Present *topologyR* as a **topological validity checker** for continuity assumptions in econometrics, neuroscience, and climate time-series. Position it as **complementary** to PH-based stacks: simpler, more interpretable for **discontinuity governance**; narrower in scope for higher-order structure.

#### 4.1.11. References

Alvarado, E., Beckelhymer, D., Dorrington, J., Lam, T., Majhi, S., Noory, J., Sánchez Muniz, M., & Strømmen, K. (2025). *Detecting the Indian Monsoon using Topological Data Analysis* (arXiv:2504.01022). https://arxiv.org/abs/2504.01022

Bauer, U. (2021). Ripser: Efficient computation of Vietoris–Rips persistence barcodes. *Journal of Applied and Computational Topology, 5*(3), 391–423. https://doi.org/10.1007/s41468-021-00071-5

Chung, M. K., et al. (2023). Unified topological inference for brain networks in temporal dynamics. *Frontiers in Neuroscience, 17*, 1140289. https://doi.org/10.3389/fnins.2023.1140289

Flammer, M., et al. (2023). Persistent homology-based classification of chaotic multivariate time series: Application to electroencephalograms. *SN Computer Science, 4*, 396. https://doi.org/10.1007/s42979-023-02396-7

Gidea, M. (2017). *Topological data analysis of financial time series* (arXiv:1703.04385). https://arxiv.org/abs/1703.04385

Guo, H., et al. (2020). Empirical study of financial crises based on topological data analysis. *Physica A: Statistical Mechanics and its Applications, 551*, 124198. https://doi.org/10.1016/j.physa.2019.124198

Kang, Y., et al. (2024). High-order brain network feature extraction and characterization via persistent homology. *Frontiers in Neuroscience, 18*, 1378837. https://doi.org/10.3389/fnins.2024.1378837

Kelley, J. L. (2017). *General topology* (Dover ed.; original work published 1955). Dover Publications.

Maria, C., Boissonnat, J.-D., Glisse, M., & Yvinec, M. (2014). The GUDHI library: Simplicial complexes and persistent homology. In H. Hong & C. Yap (Eds.), *Mathematical Software – ICMS 2014* (pp. 167–174). Springer. https://doi.org/10.1007/978-3-662-44199-2_28

Otter, N., Porter, M. A., Tillmann, U., Grindrod, P., & Harrington, H. A. (2017). A roadmap for the computation of persistent homology. *EPJ Data Science, 6*, 17. https://doi.org/10.1140/epjds/s13688-017-0109-5

scikit-TDA. (n.d.). *scikit-TDA documentation*. https://docs.scikit-tda.org/

Tralie, C., Saul, N., & Bar-On, R. (2018). ripser.py: A lean persistent homology library for Python. *Journal of Open Source Software, 3*(29), 925. https://doi.org/10.21105/joss.00925

Tymochko, S., et al. (2020). Using persistent homology to quantify a diurnal cycle in tropical cyclone convection. *Pattern Recognition Letters, 133*, 137–143. https://doi.org/10.1016/j.patrec.2020.02.003

Ver Hoef, L., et al. (2023). A primer on topological data analysis to support image segmentation and feature extraction for environmental science. *AI for the Earth Systems, 2*(1), e220039. https://doi.org/10.1175/AIES-D-22-0039.1

Wadhwa, R. R., Williamson, D. F. K., Dhawan, A., & Scott, J. G. (2018). TDAstats: R pipeline for computing persistent homology in topological data analysis. *Journal of Open Source Software, 3*(28), 860. https://doi.org/10.21105/joss.00860

Wang, Z., et al. (2023). Automatic epileptic seizure detection based on persistent homology. *Computational and Mathematical Methods in Medicine, 2023*, 9165842. https://doi.org/10.1155/2023/9165842

Xu, X., Gao, Y., Zhong, S., Li, P., & Wang, Y. (2021). Topological data analysis as a new tool for EEG processing. *Frontiers in Neuroscience, 15*, 761703. https://doi.org/10.3389/fnins.2021.761703

---

**Key external sources supporting the claims**: Wadhwa et al. (TDAstats/JOSS) ([joss.theoj.org][^1]); Bauer (Ripser/JACT) ([SpringerLink][^2]); Maria et al. (GUDHI/ICMS) ([SpringerLink][^3]); scikit-TDA docs (ecosystem overview) ([docs.scikit-tda.org][^4]); Otter et al. (PH roadmap) ([SpringerOpen][^5]); finance early-warning with PH (Ismail et al., Physica A) ([ScienceDirect][^6]); additional finance evidence (Guo et al., 2020) ([ScienceDirect][^7]); EEG/brain PH applications (Xu et al., 2021; Wang et al., 2023; Flammer et al., 2023) ([Frontiers][^8]); climate/earth-systems PH (Tymochko et al., 2020; Ver Hoef et al., 2023; Strømmen et al., 2023) ([ScienceDirect][^9]); monsoon onset via PH (Alvarado et al., 2025) ([arXiv][^10]).


[^1]: https://joss.theoj.org/papers/10.21105/joss.00860 "R pipeline for computing persistent homology in topological data analysis"
[^2]: https://link.springer.com/article/10.1007/s41468-021-00071-5 "Ripser: Efficient computation of Vietoris–Rips persistence barcodes"
[^3]: https://link.springer.com/chapter/10.1007/978-3-662-44199-2_28 "The GUDHI library: Simplicial complexes and persistent homology"
[^4]: https://docs.scikit-tda.org/en/latest/libraries.html "Libraries — scikit-tda documentation"
[^5]: https://epjdatascience.springeropen.com/articles/10.1140/epjds/s13688-017-0109-5 "A roadmap for the computation of persistent homology"
[^6]: https://www.sciencedirect.com/science/article/abs/pii/S0378437121007329 "Early warning signals of financial crises using persistent homology"
[^7]: https://www.sciencedirect.com/science/article/abs/pii/S0378437120304994 "Empirical study of financial crises based on topological data analysis"
[^8]: https://www.frontiersin.org/articles/10.3389/fnins.2021.761703/full "Topological Data Analysis as a New Tool for EEG Processing"
[^9]: https://www.sciencedirect.com/science/article/pii/S0167865520300611 "Using persistent homology to quantify a diurnal cycle in tropical cyclone convection"
[^10]: https://arxiv.org/abs/2504.01022 "Detecting the Indian Monsoon using Topological Data Analysis"

## 5. Scope & Typical Use Cases

* Economic and other **time-series**: detect connectivity regimes and structural transitions.

* **Signal/biological** data: neighborhood graphs and coverage checks.

* **Didactic** use: teaching bases/subbases, topology construction, and graph–topology bridges.

## 6. Design Principles

* **Correctness first**: include empty/full sets; track coverage; make assumptions explicit.

* **Transparency**: each step is a function with clear inputs/outputs.

* **Explorability**: fast heuristics and visual summaries for threshold selection.

## 7. Technical Approach

### 7.1. Core Algorithm

```r
# Neighborhoods under a threshold τ
subbase <- lapply(seq_along(x), function(i) which(abs(x - x[i]) <= τ))

# Base: intersections (including ∅ and the universal set)
base <- list(integer(0), seq_along(x))
for (i in seq_along(x)) for (j in i:length(x)) {
  S <- intersect(subbase[[i]], subbase[[j]])
  if (length(S) > 0) base <- c(base, list(S))
}
base <- unique(base)

# Topology from the base (closed under unions and finite intersections)
# ... (derived from base)

# Connectivity checks
is_topology_connected(topology)   # undirected DFS
is_topology_connected2(topology)  # directed DFS (sequential edges)
is_topology_connected_manual(topology)  # coverage of 1..n
```

### 7.2. Methods (Chosen By User)

* **Undirected connectivity**: build symmetric adjacency from set co-membership; DFS over present elements.
* **Directed connectivity**: impose direction among consecutive elements within each set; DFS from the minimum element.
* **Manual coverage**: verify that each original index 1..n appears in at least one set.
* **Threshold heuristics**: mean/median adjacent distance, SD, IQR/factor, DBSCAN-inspired spacing.
* **Factor sweep**: evaluate IQR factors (e.g., 1, 2, 4, 8, 16) and report base size and min/max set sizes; optional plots.

### 7.3. Metrics/Diagnostics

* **Base size** (proxy for complexity/fineness).
* **Min/Max set sizes** to assess granularity and fragmentation.
* **Connectivity (TRUE/FALSE)** under undirected vs. directed rules.

### 7.4 API at a Glance

| Function                                 | Purpose                                              | Notes                                     |
| ---------------------------------------- | ---------------------------------------------------- | ----------------------------------------- |
| `complete_topology(x)`                   | Build neighborhoods → base → topology                | For small $n$ (didactic / exact).         |
| `analyze_topology_factors(x, factors)`   | Sweep IQR factors; report base size / set sizes      | Use to select a stable factor.            |
| `calculate_thresholds(x)`                | Heuristics (mean/median diffs, SD, IQR/f, k-NN-like) | Combine with factor sweep.                |
| `visualize_topology_thresholds(x)`       | Bar/point summaries of thresholds vs base size       | Decision support.                         |
| `is_topology_connected(topology)`        | Undirected connectivity (DFS)                        | Main guardrail.                           |
| `is_topology_connected2(topology)`       | Directed (sequential) connectivity                   | Stricter variant.                         |
| `is_topology_connected_manual(topology)` | **Coverage check** (1..n present)                    | Rename suggestion: `is_topology_covered`. |

---

### 7.5 End-to-End Example: Imputation Decision

```r
library(topologyR)

x <- as.numeric(AirPassengers)  # demo series
ths <- calculate_thresholds(x)
res <- analyze_topology_factors(x, factors = c(2,4,8,16), plot = FALSE)

tau <- IQR(x)/4  # simple, transparent choice
topo <- complete_topology(x)  # for small n; for larger use thresholded subbases

is_conn <- is_topology_connected(topo$topology)

if (is_conn) {
  message("Connected: using global continuous imputation.")
  # e.g., stats::spline(...) / global kriging / smoothers
} else {
  message("Disconnected: segment-wise imputation & regime models.")
  # split by connected components; impute/model per segment
}
```

---


## 8. Installation

```r
# Development version from GitHub
remotes::install_github("IsadoreNabi/topologyR")
```

**Local build (alternative):**

```r
setwd("/path/to/topologyR")
library(devtools); library(roxygen2)
document(); install()
```

## 9. Quick Start

```r
library(topologyR)

# Small example vector
x <- c(1, 2, 3, 4, 5)

# Build a complete topology and check connectivity
topo <- complete_topology(x)
undirected <- is_topology_connected(topo$topology)
directed   <- is_topology_connected2(topo$topology)
manual     <- is_topology_connected_manual(topo$topology)

# Threshold exploration
ths <- calculate_thresholds(x)
res <- analyze_topology_factors(x, factors = c(1, 2, 4, 8, 16))
# Optional visualization
viz <- visualize_topology_thresholds(x)
```

## 10. Real‑World Impact
* **Economics**: study regime connectivity in growth/inflation sequences; relate neighborhood structure to cycle phases.
* **Engineering/IoT**: detect structural fragmentation vs. cohesion in sensor streams.
* **Education**: concrete, programmable examples of bases, subbases, and induced topologies.

## 11. Documentation

* Package manuals (EN/ES) in the repository.
* Function-level help via ?function_name after installation.

## 12. Contributing

Contributions are welcome (bug fixes, docs, new heuristics/visualizations, performance improvements). Please open issues/pull requests on GitHub.

## 13. Citation

If you use topologyR in your research/software, please cite the repository release. Example (BibTeX):

```bibtex
@software{gomez2025topologyR,
  author   = {Gómez Julián, José Mauricio},
  title    = {{topologyR}: Topological Connectivity Analysis for Numeric Data},
  year     = {2025},
  version  = {0.1.0},
  url      = {https://github.com/IsadoreNabi/topologyR},
  urldate  = {2025-09-17}
}
```

## 14. License and Author

**LICENSE:** MIT License — see LICENSE in the repository.

**AUTHOR:** José Mauricio Gómez Julián.

## 15. Roadmap & Quality Assurance

* **Roadmap.** Connected-component extraction; segment-wise helpers; optional Rcpp for base construction; adapters to TDAstats/GUDHI for hybrid workflows.

* **Quality.** `testthat` coverage for edge cases (non-consecutive indices, ties, heavy tails); reproducible seeds; `pkgdown` site; badges (CI, coverage, CRAN check).