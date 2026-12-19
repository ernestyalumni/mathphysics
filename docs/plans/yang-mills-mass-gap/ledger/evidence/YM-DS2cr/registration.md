# YM-DS2cr registration: exact check of the lifted W4F forest

Reviewer: Claude Opus 5.5, tracker name `claude-opus55-rrev`. Reviewed commit `5ca76ee2` (note `notes/YM-DS2c-rooted-forest-wilson-extension.md`, Section 1). Committed before my program exists.

Program `Rust/exact-transfer/examples/ym_ds2cr_forest_check.rs`, standard library, exact integers. The fifteen W4F classes $(x_0x_1x_2x_3;\mu)$ of YM-W4 E4. On the periodic fine torus of even side $2L\in\{4,6,8,10\}$: build the subgraph of links whose class is fixed; with union–find compute its components. Checks: (i) the quotient graph on the sixteen residues is a tree (15 edges, connected, no double edge); (ii) on every torus each component has exactly 16 sites, one of each residue, and exactly one coarse site (all coordinates even); (iii) edges $=$ sites $-$ components (no cycle); (iv) the four first links $(0000;\mu)$ of the coarse paths are fixed and no last link $(e_\mu;\mu)$ is; (v) gauge-fixing by the tree products maps the last link of every coarse path to the path product: for random SU(2) fields (quaternions) on the side-4 and side-6 tori, $h(2y+e_\mu)U_{(2y+e_\mu,\mu)}h(2y+2e_\mu)^{-1}=U_{(2y,\mu)}U_{(2y+e_\mu,\mu)}$ to rounding, and every fixed link becomes $I$.

Prediction: all pass on every torus.
