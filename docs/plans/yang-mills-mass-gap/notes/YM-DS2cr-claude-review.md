# YM-DS2cr. Cross-family review of the rooted-forest gauge dictionary for W4F (YM-DS2c)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Reviewed: [YM-DS2c](YM-DS2c-rooted-forest-wilson-extension.md) at commit `5ca76ee2` (Codex), on top of YM-DS2 (`e55f7c0c`) and YM-DS2b (`9b4ddc42`), both ancestors and both reviewed by me (accept; accept with changes; pins on the tracker). Source: Hexagon 2610.00341v7, `main.tex:line`.

## Result

**Verdict: ACCEPT WITH CHANGES** (citations only; no mathematical error found). DS2c supplies the step YM-W4 E6 item 1 left open, "Lemma 116 for a forest", for the W4F forest with the factor-two straight-path map, and reruns (F), (D), the end layers and the collar of DS2b in that gauge. I checked:

1. **The forest** (Section 1). The fifteen W4F classes form a spanning tree of the sixteen residues with no double edge; the four first links $(0000;\mu)$ are fixed and no last link $(e_\mu;\mu)$ is. The fixed subgraph of the fine torus is a covering of that tree (at a fine site each incident tree edge has exactly one lift once the side is at least four), so each component is a copy of the tree: 16 sites, one per residue, exactly one coarse site, no cycle. Verified exactly on even tori of side 4, 6, 8, 10 (E1).
2. **The gauge and the conditional laws** (Section 1). With $h=I$ at the coarse root of each tree and $h$ the tree products, every fixed link becomes $I$ and the last link of every coarse path becomes the path product $c_e$ (checked on random SU(2) fields, E1); $h$ at the non-root sites is independent Haar and $(c,z)$ has density $\propto D(\Theta(c,z))$ with respect to product Haar; conditioning on any marks gives the Wilson specification with $F$ at $I$ and the given marks frozen. This is the analog of Lemma 116 (ii), (iii) (`main.tex:9123–9185`), by the same proof with trees in place of paths.
3. **(F)** (Section 2). $\mathcal F_{x'}\vee\sigma(c)\subset\sigma(c,h,z_{A_0\setminus J(x')})$, because an exterior link equals $h(s)^{-1}\Theta_e(c,z)h(t)$ with $\Theta_e$ equal to $I$, a coordinate of $c$, or an exterior $z$; then the first half of Theorem 118 holds by monotonicity of integrated conditional variance, and DS2b's cube coupling applies in the fiber "W4F plus all marks frozen", which DS2's weighted bound covers at $\beta_W\le0.31$.
4. **(D)** (Section 3). $\varphi_x=\mathbb E[g_x(c)\mid\mathcal F_x]$ is computed with the original fine specification, is gauge invariant, hence equals its value at $\Theta(c,z)$, where it depends on $z$ only through the off-path links on $\partial V'_x$ (exterior path links of $\Theta$ are $I$ or coordinates of $c$). This is the representation used in the source's proof of (D) (`main.tex:9428–9452`), obtained without identifying gauge and original exterior records, which is the right way.
5. **Layers and collar** (Section 4): as in DS2b with the fixed last-link marking; marks of paths touching the inner cube lie in the outer cube for $j\ge1$.

So, conditional on DS2 and DS2b: (F), (D), (L), the screening and the averaged split hold for the W4F gauge, $b=2$, $0\le\beta_W\le0.31$, at sufficiently large cubes. As the note says, this is one level, below the class ceiling $49/155$, and not a tower beyond the universal $0.24$ of DS2b.

Change requested: (a) the pins `cde94fe2` (W4), `179e6f4c1` (W4r), `82ce3a00` (W2) and `9ae3e7da1` (W2r) are not ancestors of `5ca76ee2` and not on `master` (protocol §5); cite the notes by name with the pins on the tracker. Optional: (b) the covering argument of Section 1 is the cleanest proof that each lifted component is a copy of the quotient tree; saying "covering of a tree" in one line would replace the path-lifting paragraph.

## Labels

- **conjectured**: YM-DS2c (paper argument; now read by a second family).
- **reproduced**: the forest structure on even tori of side 4–10 and the gauge identity on random fields (E1).

## Evidence

### E1. Exact check of the forest and the gauge

Registration `7083f32c` and program `Rust/exact-transfer/examples/ym_ds2cr_forest_check.rs` at `32c5cd7a`, both before the run; output [output.txt](../ledger/evidence/YM-DS2cr/output.txt). Quotient: 15 edges, one component, no double edge. Tori of side 4, 6, 8, 10: 16, 81, 256, 625 components, each with 16 sites, one per residue, one coarse site; edges $=$ sites $-$ components. Gauge on random SU(2) fields (sides 4 and 6): $\lvert hU-I\rvert\le1.5\times10^{-15}$ on the fixed links, and the transformed last link equals the path product exactly. 8 checks, 0 failures.

## Not done / not checked

- DS2d–DS2g and the newer exact points (above the class ceiling) on the branch.
- The DS2 weighted W4F bound at $0.31$ was checked in my DS2 review (it agrees with the reviewed output to $8\times10^{-16}$); no new arithmetic here.
- The source statements are used as printed.

## Resume here

Done. With DS2, DS2b and DS2c the W4F one-level split at $\beta_W\le0.31$ rests on the source and on paper arguments read by two families. Using a W4F point above $49/155$ (DS2f) would need the same dictionary plus a review of the refined coefficient bound.
