# From the starting Wilson seed to the selected Minkowski energy band

**Kernel-checked conditional theorem.** Fix a positive integer physical length $L$ and an ordered original Wilson family. Suppose the outer physical periods eventually have the form $2\,2^{j(k)}L$ with $j(k)\to\infty$. Along the mixed hierarchy's original ordered mesh–volume filter, require frequent regulators with nonnegative bare coupling and
$$\kappa_a(t)=2\log Z(t;2t,2t,2t)-\log Z(2t;2t,2t,2t)\le 1/45\qquad\text{for each axis }a,$$
where $t=L$ times the mesh denominator, and the first partition has its short side in direction $a$. Each ratio uses one fixed coupling and the original normalized product Haar law. Then, under the pinned construction's regularity, order, and attachment hypotheses, the selected Minkowski theory has zero energy projection on $0<E\le b$ whenever $b<\log(45/44)/L$. Existence of this initial physical seed remains **conjectured**.

The general theorem assumes a `Chamber`, `Spread`, `Resolution` with its `Out` and `receives` hypotheses, `Basic`, `Smooth`, `Homogeneous`, `Attachment`, `FieldCore`, and the original `Ordered` and `Makes` conditions.
The [YM-O09 instantiation](YM-O09-seed-on-original-construction.md) obtains them from
the original `Spec.Final` and `Almanac`. The seed and period geometry remain
hypotheses of `final_band_from_wilson_seed`. The period-audited R25 family supplies
the required geometry on a selected refinement. The unmodified `fundedRun` witness
still needs its own period formula. The projection statement includes the case
of a theory with only the vacuum.

The original schedule has odd mesh denominators and periods divisible by four.
Hence the seed-side length $L$ times the denominator is even exactly when $L$
is even. The opposite-slice winding diagnostics in R49 and R61–R65 apply to the
R56 seed on this schedule only for even $L$. A dyadic period $2\cdot2^jL$ is
divisible by four when $j\ge1$ or $L$ is even. The dyadic outer periods are
distinct from the mesh-index short sides: at fixed $L=4$, the latter can include
4 and 12, while 8 is excluded by odd denominators.

## What F03 supplies

The starting box has one short side. To double every length, the three transverse swaps compare unequal rectangles of the same scalar Wilson partition. R54 and R55 identify the transfer in each direction and prove the original one-direction collision inequality without an assumed list of continuum eigenvalues. Positivity gives real logarithms. The scalar inequalities give the two required bounds on a second cost $r$ from an initial cost $p$: $r\le(29/50)p^2$ for $p\le1/9$ and $r\le(5/8)p^2$ for $p\le3/16$. The unchanged F03 four-direction induction then gives $\kappa_a(2n)\le44\kappa^2$ whenever all the costs at $n$ are at most $\kappa\le1/45$.

Thus at fixed bare coupling the initial seed gives the cost bound $(44/45)^{2^j}/44$ at every dyadic multiple $2^jt$. At that scale the short/full partition ratio appearing in R48 is exactly the exponential of this cost. The diverging dyadic physical periods make the required error tolerance arbitrarily small. Intersecting that eventual geometry with the frequent initial seed gives the R48 input in the selected order. No fitted energy or measured sector stands in for the full partition.

**Verification.** The clean Docker replay at Wilson revision `3456e5e75cf8d4cd558955a5c7638fba2d68f464` checked 177 declarations. It verifies that the imported F03 declarations match the named statements and proofs in the independent formalization. The new theorem does not select a physical family on which the starting inequality holds. [Four-direction recurrence](../ledger/evidence/YM-R56/WilsonRecursion.lean) · [Original dyadic ratio](../ledger/evidence/YM-R56/WilsonDyadic.lean) · [Selected energy projection](../ledger/evidence/YM-R56/WilsonSeedBand.lean) · [Kernel receipt](../ledger/evidence/YM-R56/lean-audit.txt).
