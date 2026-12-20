# YM-DS2dr. Cross-family review of the augmented W4F forest for even straight-path factors (YM-DS2d)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Reviewed: [YM-DS2d](YM-DS2d-even-path-forest-tower.md) at commit `3f17380e` (Codex), on top of YM-DS2c (`09bee095`, an ancestor, reviewed by me: accept with changes), YM-DS2b and YM-DS2 (reviewed; pins on the tracker). Source: Hexagon 2610.00341v7, `main.tex:line`.

## Result

**Verdict: ACCEPT** (no change required). DS2d extends the W4F forest dictionary to straight paths of any even length $b$ and so the one-level split of DS2c to every composite map of the factor-two tower, uniformly in $b$, at fixed $\beta_W\le0.31$. I checked:

1. **The augmented forest** (Section 1). Contract each W4F tree to its even root; the last link of each two-link segment is then an edge between consecutive even roots, and a long path is a chain of $b/2$ such edges between $b$-grid sites. Interior vertices of chains in different directions differ (a $\mu$-chain's interior vertex has its $\mu$-coordinate $\not\equiv0$ mod $b$ and all others $\equiv0$), and collinear chains share only endpoints, so chains meet only at $b$-grid sites. Cutting one edge per chain leaves disjoint stars, one per $b$-grid site, plus isolated roots; re-expanding trees joined by a forest gives a forest. Every link of a long path except the retained mark is fixed, and since every $b$-grid site is a root the transformed mark equals the long-path product. Verified exactly (E1).
2. **Heredity** (Section 2). The added fixed links lie in the free set of W4F, so the augmented specification is the W4F specification with a further frozen set; DS2's weighted hereditary bound and DS2b's injection bound apply unchanged, with the same weights and six blocks per remaining free link. This is exactly why the hereditary form matters.
3. **Geometry** (Section 3). (F) and (D) as in DS2c with $A_{0,b}$; for the end layers and the collar the retained mark is chosen per comparison within the two-link segment that meets the relevant layer or inner cube, which the construction allows for any choice; the distances ($s-\frac72$, $j-\frac12$) do not depend on $b$.
4. **Tower and top law** (Section 4). The composite factor $2B=2^{K-j+1}$ is even; the descent and telescoping are those of my R-TOW review. The top-law Poincaré inequality for gauge-invariant functions follows from the cube coupling in the W4F specification with nothing frozen, through the larger record $\sigma(h,z_{A\setminus J})$, and descends by Theorem 94 (ii) (`main.tex:7851–7852`). This also confirms, at $\beta_W\le0.31$, my R-TOW remark that (H1) is available at fixed coupling.

Together with DS2e and DS2f (reviewed: accept), the same argument runs at $\beta_W\le0.3163$ with $\alpha<0.99986$ and correspondingly larger thresholds.

## Labels

- **conjectured**: YM-DS2d (paper argument; read by a second family, no error found).
- **reproduced**: the augmented forest and its gauge identities (E1).

## Evidence

### E1. Exact check of the augmented forest

Registration `df77e90d` and program `Rust/exact-transfer/examples/ym_ds2dr_augmented_forest_check.rs` at `dd397a52`, both before the run; output [output.txt](../ledger/evidence/YM-DS2dr/output.txt) (0.9 s). For $b=2,4,6,8$ and coarse sides $3,4$ (fine sides 6 to 32), three random choices of the retained segment on every long path: the fixed set is a forest (edges $=$ sites $-$ components), every component contains at most one $b$-grid site, and every long-path link except the mark is fixed. On the tori of side at most 16 ($b=2,4$), with random SU(2) fields and $h=I$ at the roots, every fixed link becomes $I$ to $1.6\times10^{-15}$ and every mark becomes its long-path product to $4\times10^{-16}$. 28 checks, 0 failures.

## Not done / not checked

- Section 5 of DS2d (a supplementary weight optimization that did not pass $0.3162$; superseded by DS2f).
- The source statements are used as printed.

## Resume here

Done. With DS2, DS2b, DS2c, DS2d, DS2e and DS2f reviewed, the fixed-coupling straight-path tower up to $\beta_W=0.3163$ in the W4F forest gauge, with (H1) for the top law at fixed coupling, rests on paper arguments now read by two model families (label: conjectured); none of it reaches a coupling that grows with the cutoff.
