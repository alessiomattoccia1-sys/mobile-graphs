# Mobile Graphs

**Exact Storage–Recourse Trade-offs for Adaptive Path-Template Libraries**  
Alessio Mattoccia · Independent Researcher, Italy · Research preprint v1.4 · 2026

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24791273-196c70)](https://doi.org/10.5281/zenodo.24791273)

A mobile graph separates persistent operations from the request-specific structure that composes them. A retained procedure records its expansion into primitive operations and the dependencies that govern safe reuse. The paper asks how many explicit slots a library needs before a revision, given budgets for segments, construction after revision and wildcard use.

- Uniform projections make one common design optimal. A concentration factor bounds the gap for other families.
- Once fresh construction crosses an exact threshold, concrete two-segment requests reduce to endpoint covers. Single paths give bipartite matching. Lists of alternative paths yield hypergraph transversals.
- The sharp gap for an explicit scenario cap includes overlapping endpoints. Fixed-order uniform marginals can coexist with a gap exponential in primitive path length.

These are representation-cost results. Query latency, physical storage, semantic discovery and industrial performance require their own measurements. Universal Database Layer provides a separate implementation context. Its experiments did not establish a performance advantage specific to the polymorphic database. [UDL preprint](https://doi.org/10.5281/zenodo.24756551)

## Read and reproduce

- [PDF](paper/Mobile_Graphs_v1.4.pdf) · [LaTeX](paper/latex/Mobile_Graphs_v1.4.tex) · [Project website](https://mattoccia.com/ricerca/mobile-graphs/) · [Zenodo](https://doi.org/10.5281/zenodo.24791273)
- [Reproduction and installation](reproducibility/README.md) · [Original experiment code](experiments/) · [Results and diagnostics](results/) · [Executable example](examples/two_stars.py)
- [Proof locations](proofs/README.md) · [Custody and exclusions](documentation/PROVENANCE.md) · [Internal review summary](review/REVIEW_SUMMARY.md)

Eight available original experiments replayed in the reviewed environment. Seven JSON outputs matched byte for byte. MG08 matched in all mathematical fields under the original protocol, which excludes its historical replay metadata. The factual status of later campaigns whose primary artifacts were unavailable is recorded in the paper. Independent replication and peer review remain pending.

## Cite and reuse

Mattoccia, A. (2026). *Mobile Graphs: Exact Storage–Recourse Trade-offs for Adaptive Path-Template Libraries* (v1.4). Zenodo. [10.5281/zenodo.24791273](https://doi.org/10.5281/zenodo.24791273)

Original experimental software is MIT-licensed. Original article, LaTeX, figures and numerical results are CC BY 4.0. Third-party dependencies and referenced literature retain their terms. [Licensing](documentation/LICENSING.md) · [Citation metadata](CITATION.cff)
