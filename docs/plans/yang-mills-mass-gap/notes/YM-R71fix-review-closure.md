# YM-R71fix. Closing the reviews of the temporal-slab bound and the magnetic response

Worker: Claude Opus 5.5 (tracker session `claude-r71fix`), request R-25. Base: the YM-R71 author revision 6351f45, which adds to the proof revision 196e1ab the sentence that both copies of a slab carry the same parameter. Reviews read: [the first YM-R71 review](YM-R71-claude-review.md) (changes C1 to C5), [the second YM-R71 review](YM-R71-claude-review-b.md) (changes (1) to (5)), [YM-R70](YM-R70-magnetic-response.md) at its reviewed revision and [its review](YM-R70-claude-review.md) (findings 7 to 11). The commit hashes of the review branches and of the reviewed YM-R70 revision are not on this branch; they are listed on the tracker thread of this packet.

## Result

1. Every change requested by the two YM-R71 reviews is applied in the proposed correction of `notes/YM-R71-temporal-slabs.md` on this branch, as a diff against 6351f45 (table in section A). The corrected statement: with \(D=256\), \(\delta=1/6604900\), \(L=\log(32/\delta)\), \(\ell=\lceil L/\operatorname{asinh}(3/(2\beta))\rceil\) and \(m=\lfloor t/\ell\rfloor\ge4\), every \(|\lambda|\le\log(1+\delta)/(2\ell)\) gives \(0\le\kappa\le384\,t^3m\,2^{-m}\) for the time direction. The window contains \(|\lambda|\le c/(1+\beta)\) with \(c=\log(1+\delta)/(2(1+L))\in(3.75334,3.75335)\times10^{-9}\), and \(\kappa\to0\) whenever \((1+\beta)\log t=o(t)\).
2. All numerical endpoints were rechecked in exact rational arithmetic (section B). The two reviews' values are confirmed. One endpoint of the paper is improved: in the finite example \(8M=3\cdot819\cdot2^{55}<2^{67}\), so \(\kappa<2^{-752}\) (the paper states \(2^{-750}\)). The isotropic slice of the window is exactly \(0<\beta\le\log(1+\delta)/4\approx3.785\times10^{-8}\), and \(|\lambda|\beta<5.924\times10^{-9}\), \(g_0^2>5.197\times10^4\) on the whole window.
3. The same slab representation, with spatial layers in place of temporal slabs, bounds the three spatial-axis costs of the YM-R71 boxes by \(384\,t^4\,2^{-t}\) (section C). In the YM-R71 window the four-axis analog of the seed condition therefore holds as soon as the time-direction bound is below \(1/45\).
4. YM-R70: three passages conflate a time-direction threshold on anisotropic boxes with the seed (Result paragraph; the sufficiency sentence after (4); the sentence "Thus this calculation proves the seed" after (5)). The couplings and the cost of YM-R70 have the same normalization as the Lean `shortCost (logBox G β)`; there is no factor error. The mismatch is structural, and it has a quantified part: the seed asks for all four axes (`∀ a`), and YM-R70's own estimates give all four only for window constant \(c<1/4\), not for its stated \(c<1/\sqrt8\) (from (5) alone, \(8s^2\) against \(4s^2\)). Replacement text is in section E and as a patch that applies to the reviewed revision.
5. The two YM-R71 reviews are independent derivations with separate code, but not independent in the strict sense: same model family, the same request and inputs, and the second reviewer saw the first review's verdict and topic list in a commit subject before writing its own preliminary verdict (section D).
6. The isotropic conclusion stays open. Nothing here bears on \(\lambda=\beta\) at growing \(\beta\).

## Labels

- Items 1 and 3 (the analytic statements): **conjectured**. Item 1 is the author's paper proof, rederived by two reviewers of one model family; item 3 is my paper derivation and has had no review.
- Item 2 and every number in section B: **reproduced** (exact rational enclosures; the reviews' Python and Rust checks are independent earlier computations of the same quantities).
- Item 4: the normalization comparison is a reading of the Lean definitions opened in this session (**source-claims** for the definitions, my reading of them is unreviewed); the four-axis window constant \(c<1/4\) is **conjectured** (paper derivation); the finite sign sequences are **reproduced** (two exact routes agree, and the values match the YM-R70 control file and its review).
- Item 5: a record of commit times, commit subjects and the reviewers' own statements; no truth label applies.

## Evidence

### A. The YM-R71 changes and where they are applied

Diff: `git diff 6351f45 -- docs/plans/yang-mills-mass-gap/notes/YM-R71-temporal-slabs.md` on this branch.

| request | content | applied in the R71 note |
|---|---|---|
| C1, (2) | comparison with R67b (same family, window of order \(t^{-2}(\log t)^{-1/2}\), stronger at \(t=128\)), R16/R18/R19 (other family), R19's isotropic interval, R20 | new subsection "Comparison with other windows" |
| C2, (3) | replace "the proved window shrinks" by the invariant bound and its structural reason | Result; new subsection "The boundary of the window" |
| C3, (1) | explicit \(c\), the inequality \(\ell\le(1+L)(1+\beta)\), finite-\(t\) form \(384t^3m2^{-m}\) | Result; tail paragraph after (5) |
| C4, (5)/§7 of the second review | the tie of the two copies and the identical list; both necessary | "Exact cancellation" (the double as an explicit cyclic list; a paragraph on necessity with the \(\mathbb Z_2\), \(Q_8\) and binary tetrahedral counterexamples) |
| C5 | growth condition \((1+\beta)\log t=o(t)\); sharper log bound; exact degrees 40 and 86 | Result; tail paragraph; degree paragraph; margin paragraph after (4) |
| (4) | positivity of \(Z(B;z)\) on \([0,1]\); "log polynomials" to "log series" | after the necessity paragraph; sentence after (5) |
| (5) | one projection per period gives the same polynomial; the width-one remark on the finite controls | after the slab identity; "Finite control" |
| (none; correction) | \(\kappa<2^{-752}\) in the finite example, and the recipe value \(\ell=65\) at \(\beta=5\) | finite example |
| (none; scope) | the note is about one axis of anisotropic boxes, not the seed | Result; Labels; "Not done" |

Two remarks go slightly beyond the requests and are marked as such in the note: the closing radius 60 of the deletion induction (a consequence of the second review's finding 4) and the crossovers \(t=2080\) and \(t=390\) at \(\beta=5\) that follow from it. The theorem itself keeps the author's radius 2 and constants.

### B. Exact rechecks

Checker: `Rust/exact-transfer/examples/ym_r71fix_endpoints.rs` (Rust, exact rationals from the crate's `exact` module; logarithms and square roots only through rational enclosures). From the repository root, with a scratch target directory:

    cd Rust/exact-transfer
    cargo build --release --offline --example ym_r71fix_endpoints
    <target>/release/examples/ym_r71fix_endpoints > ledger/evidence/YM-R71fix/endpoints.txt

Run time 2.5 s on one core; the last line is `ALL ASSERTIONS PASSED`. Each statement below is an `assert!` in the program; decimals are printed for reading.

- Disk, paper form: \(2e\delta/(1-2e\delta D^2)\) divided by \(a/2\) is \(4.4721\times10^{-4}\) with \(e<2.7183\) and \(4.4750\times10^{-4}\) with \(e<2.72\) (the first review gives \(4.475\times10^{-4}\), the second \(4.472\times10^{-4}\)). The bound \(e<27183/10000\) is the degree-16 Taylor sum plus its remainder.
- Sharper disk: \(E_1=(514/513)^{257}=1.6495\); departure \(\theta_2=5.1639\times10^{-7}\); \(\eta=5.1639\times10^{-7}\). The induction closes at radius 60 (departure \(8.3375\times10^{-4}<1/514\)) and fails at 61; the largest closing radius is \(60.62\).
- \(L\): \(19.16905<L<19.16906\), from \(\exp\) enclosures of the two endpoints compared with \(32/\delta=211356800\).
- Constants: \(c_1=\log(1+\delta)/(2(1+L))\in(3.753341,3.753344)\times10^{-9}\); \(c_2=1/270800900=\delta/41\) satisfies \(c_2\le(\delta-\delta^2/2)\cdot5/202\), hence is admissible.
- Boundary: \(|\lambda|\beta<3\log(1+\delta)/(4L)\le5.923719\times10^{-9}\); \(g_0^2>51971\).
- Isotropic slice: \(\ell(\beta)=1\) exactly for \(\beta\le\beta_1=3/(32/\delta-\delta/32)=1.4194\times10^{-8}\) (a rational number, since \(2\sinh L=e^L-e^{-L}\)); \(\ell(\beta)\le2\) exactly for \(\beta\le\beta_2=3/(2\sinh(L/2))=2.063541\times10^{-4}\). Since \(\beta_1<\log(1+\delta)/4<\beta_2\) and \(\log(1+\delta)/6<\beta_2\), the line \(\lambda=\beta\) lies in (2) exactly for \(0<\beta\le\log(1+\delta)/4\in(3.785068,3.785069)\times10^{-8}\). R19's interval endpoint \(\log(301/300)/2\) exceeds \(1.6638\times10^{-3}\).
- Finite example: \(m=819\), last slab 96; \(109/100<(21/20)^2\); electric bound at \(q=(3/4)^{80}\) is \(2.6719\times10^{-3}\,\delta\); magnetic bound \(0.4921\,\delta\) at \(x=160/2^{31}\) and \(0.2953\,\delta\) at the actual largest width 96; \(8M=88522754275594469376\), \(2^{66}\le8M<2^{67}\), so \(\kappa<2^{-752}\); with \(\eta\), \(\kappa<2^{-773}\) (the second review gives \(2^{-773.6}\)).
- Recipe at \(\beta=5\): \((3/10+\sqrt{109/100})^{64}<32/\delta\le(3/10+\sqrt{109/100})^{65}\), so \(\ell=65\); the window is \(|\lambda|\le\log(1+\delta)/130\ge1.164636\times10^{-9}\), and \(2^{-31}\) lies in it.
- Crossover at \(\beta=5\), \(\ell=65\): the paper bound first gives \(\kappa<1/45\) at \(t=3640\) (\(m=56\); every block \(4\le m\le55\) fails at its first \(t\), and the bound increases with \(t\) inside a block). This confirms the first review's floating value. With \(\eta\): \(t=2080\). With radius 60: \(t=390\). At \(t=128\), \(m=1\).

The YM-R70 controls are in section E.

### C. The three spatial axes of the YM-R71 boxes (paper derivation, unreviewed)

The seed asks for `shortCost` along every axis (section E). For spatial axis \(a\) the short box has time \(2t\), side \(t\) along \(a\) and \(2t\) along the other two spatial axes; the long box is the cube of side \(2t\). Use YM-R71's representation on both, with the same temporal slabs (\(m_a=\lfloor2t/\ell\rfloor\ge1\) slabs of width in \([\ell,2\ell)\)), so every mark is bounded by \(\delta\) and the graph degree by \(D\) exactly as in YM-R71. Index each mark by the base point of its edge or square. A mark with base \(x\) reads variables (cut links, vertex gauges, bridges) attached to the points \(x\) and \(x+e_i\) only. Give every mark whose base has \(a\)-coordinate \(k\) the parameter \(z_k\), \(k=0,\ldots,t-1\), on the short box, and give the same \(z_k\) to the marks with \(a\)-coordinate \(k\) and \(k+t\) on the long box.

Setting \(z_k=0\) removes these marks. On the short box the remaining marks have bases \(k+1,\ldots,k+t-1\) and read points \(k+1,\ldots,k+t\), the last one being \(k\) modulo \(t\); on the long box the remaining marks form two arcs of the same shape, and no variable is read from both arcs. Since expectations of products of marks reading disjoint independent variables factor, \(Z_{\mathrm{long}}=Z_{\mathrm{short}}^2\) on the hyperplane \(z_k=0\). As in YM-R71, every monomial of \(2\log Z_{\mathrm{short}}-\log Z_{\mathrm{long}}\) then contains every \(z_k\), and all coefficients below degree \(t\) vanish after \(z_k=z\). Bound (4) gives
\[
 |\kappa_a|\le 8M_a2^{-t},\qquad M_a=24\,t^3m_a\le48\,t^4,
\]
that is \(|\kappa_a|\le384\,t^4\,2^{-t}\). (The lower bound is not needed for the seed's inequality and is not claimed.) Since \(m\le t\), the time-direction bound \(384\,t^3m\,2^{-m}\) dominates; for instance \(384\,t^4\,2^{-t}<10^{-8}\) for \(t\ge60\). The cancellation here is at degree \(t\) because spatial locality has range one, whereas temporal smallness needs slabs of length \(\ell\).

### D. Information independence of the two YM-R71 reviews

From the commit records (author dates, all converted to UTC) and the two notes:

- Author: Codex (session `codex-pi`), proof revision 196e1ab at 06:11 UTC and the shared-parameter sentence 6351f45 at 06:18 UTC on December 6.
- First review: Claude Opus 5.5. Claim 06:42, preliminary verdict 06:50, Rust checks 07:00, final verdict 07:03 UTC. It reviewed 196e1ab with the one-line clarification and cites "the PI's note" on the tie. It could not have seen the second review, which began three hours later.
- Second review: Claude Opus 5.5, the same model family as the first. Claim 10:08 UTC. At 10:12 UTC, by the reviewer's own disclosure, a `git log --all | grep R67` printed the subject line of a commit of the first review. The only commit message of the first review containing "R67" (checked with `git log` over its commits) is that of the final-verdict commit, whose subject reads "final verdict, accept with minor changes; comparisons with R16-R20 and R67b; boundary against isotropy". The leaked information is therefore the verdict category and the list of three topics, not only the verdict. The second reviewer's preliminary verdict, committed at 10:20 UTC, is "accept, with minor changes", the same category. Its final verdict commit is at 10:38:50 UTC, and the comparison with the first review is committed at 10:39:28 UTC, 38 seconds later, followed by a one-line edit at 10:39:43. The note states that the comparison was written after the verdict commit; the 38-second interval is compatible with that statement but does not by itself demonstrate it.
- Shared inputs: both reviews treat the same five invalidation attempts in the same order (seam crossing, repeated marks, global gauge variable, unequal widths, normalized omitted factors), which indicates a common request text; I did not read the request queue. Both opened the same program notes (R16, R18, R19, R20, R67b).
- Independent parts: the computations. The first review wrote an abelian \(\mathbb Z_2\) brute force with explicit bridge enumeration and a degree enumeration; the second wrote \(Q_8\) and binary tetrahedral models with non-abelian vertex gauges, complex slab parameters and its own degree enumeration. Their numerical agreements (degrees 40 and 86, the disk ratio, \(|\lambda|\beta<5.92\times10^{-9}\), the isotropic slice, \(t=3640\)) are agreements of separate programs on the same paper formulas.

Assessment: the reviews are two separately computed rederivations by one model family from a shared prompt, with a known leak of the first verdict's category and topic list into the second before its preliminary verdict. They count as one family's review with two independent computational checks, not as two independent families. A review by another model family, or by a human expert, would be needed for the program's "verified" label on any computational statement, and the analytic statements stay **conjectured** in any case.

### Which statements have a paper proof and which a machine proof

| statement | paper proof | machine proof |
|---|---|---|
| YM-R71: integral identity \(Z_n/a_0^{n\lvert E\rvert}=\operatorname{Tr}[(VK)^nP]=\mathbb E\prod(1+f_i)\) | author; both reviews rederived | finite groups only: \(\mathbb Z_2\) (author, first review), \(S_3\) (author), \(Q_8\), \(2T\) (second review), exact |
| one projection per period suffices | second review (covariance) | \(\mathbb Z_2\) (first review), \(Q_8\) (second review) |
| mark bounds \(\|p_w-1\|_\infty\le(1+q)/(1-q)^3-1\), \(e^{\lvert\lambda\rvert w}-1\) | author, using R16's ratio bound; both reviews | Bessel ratio bound only in floating point (both reviews), not enclosed |
| degree bound \(D\) | author (152); both reviews | exact enumeration on small cubic tori (both reviews: 86 and 40) |
| deletion induction, disk, (4) | author; both reviews | the scalar inequalities only, exact (author's `slabs.py`, both reviews, this checker) |
| cancellation below degree \(m\) | author; both reviews | finite groups, exact, including the necessity counterexamples |
| tail (5), constants, finite SU(2) example | author; both reviews | exact (all four programs) |
| spatial-axis bound (section C) | this note, unreviewed | none |
| anything in Lean | none | none: no YM-R71 statement is kernel-checked |
| YM-R70 identities (1)-(3) and window | author; cross-family review | finite four- and eight-state models, exact (author, review, this checker) |

### E. YM-R70: wording, normalization, replacement text

**The seed, as defined in Lean.** Opened in this session: `ledger/evidence/YM-R56/WilsonSeedBand.lean:11` (`SeedAtScale`), `YM-R56/BoxRules.lean:151-155` (`shortBox`, `shortCost`, `shortCost_eq`) and `:209` (`wide_short_side_recurrence`), `YM-R56/WilsonRecursion.lean:10,33` (`realBox`, `logBox`), `YM-R56/WilsonDyadic.lean:28-30` (`allowance`, `dyadic_cost`), `YM-R54/GraphTorus.lean:18` (`spaceEnergy`), and `LEAN@3456e5e:YM/Gauge/MatrixGroup.lean:73,112` (`repDim`, `price`). `SeedAtScale C order L` holds when, frequently in the filter `order.fuse` (period index outside, mesh index inside), with \(\beta\) the regulator's `C.beta` at that pair and \(b\) equal to \(L\) times the mesh denominator, one has \(0\le\beta\) and `∀ a, shortCost (logBox G β) b a ≤ 1/45`. Here `shortCost F n a = 2 F(shortBox n a) - F(2n,2n,2n,2n)`, `shortBox n a` has side \(n\) along \(a\) and \(2n\) elsewhere, `logBox` is the natural logarithm of `realBox`, the integral of \(\exp(-\beta\,\mathrm{spaceEnergy})\) against product Haar probability, `spaceEnergy` sums `price` of every plaquette \(i<j\) at every site once, and `price u = 1 - Re tr(u)/repDim` with `repDim` the dimension of the defining representation.

**Normalization comparison.**

| item | YM-R70 | Lean seed | agree? |
|---|---|---|---|
| plaquette weight | \(e^{\beta\tau}\) temporal, \(e^{\lambda\tau}\) spatial, \(\tau=\operatorname{tr}/2\), unshifted | \(e^{-\beta(1-\tau)}\) for SU(2) with repDim 2, every plaquette once | yes: the shift \(e^{-\beta}\) per plaquette and the Haar normalization cancel because the long box has exactly twice the plaquettes and links |
| cost | \(2\log Z_t-\log Z_{2t}\), spatial side \(2t\) | `shortCost` along axis \(a\), natural log, `shortBox` | yes for axis 0 |
| threshold | \(\kappa\to0\), hence \(\le1/45\) eventually | \(1/45=\) `allowance 0` | yes as a number |
| axes | time only | `∀ a` (four axes) | **no** |
| couplings | \(\beta\) temporal, \(\lambda\ll\beta\) spatial | one isotropic `C.beta` | **no**: bare coupling \(g_0^2=4/\sqrt{\beta\lambda}\) and anisotropy \(\sqrt{\beta/\lambda}\) |
| sequence | eventually in \(t\), any \(\beta\le c_0\log t\) | frequently along the regulator filter at fixed \(L\) | **no** |

So there is no factor error in YM-R70's couplings or cost. The number \(1/45\), however, is not a one-axis threshold. It is calibrated by the four-axis recursion `wide_short_side_recurrence`: from the seed on all four axes, three transverse doublings raise the bound to \(2.013\kappa\), \(4.08\kappa\), \(8.38\kappa\) (each step \(A\mapsto2A+\tfrac{29}{50}A^2\)), the terminal step gives \(\tfrac58(8.38\kappa)^2\le44\kappa^2\), and \(\kappa\le1/45\) makes \(44\kappa^2\le\tfrac{44}{45}\kappa\). A time-direction bound alone supplies no input to this chain. On the isotropic box the four axis costs coincide by a permutation of the axes, which is why one direction suffices there and only there.

**Quantified consequence for the YM-R70 window.** Write \(s=\lambda t\sqrt F\). For spatial axis \(a\) the short box has period \(2t\) and \(F/2\) spatial squares. Bound (5) gives \(\kappa_a(\lambda)\le\kappa_a(0)+4\lambda^2(F/2)(2t)^2=\kappa_a(0)+8s^2\), against \(\kappa(\lambda)\le\kappa(0)+4s^2\) for the time axis. From (5) alone the time axis is certified below \(1/45\) for \(s\le(1/180)^{1/2}=0.0745\) (neglecting \(\kappa(0)\); the review's value), and all four axes for \(s\le(1/360)^{1/2}=0.0527\). In the refined window the spatial axes run with \(\sqrt2\,s\) and \(\delta_a\le H_\infty/(8t)+(F/2)E_{2t}\), so the remainder is \(O(t^{8c^2-1/2}\log t)\): all four axes vanish for \(c<1/4\), the time axis for \(c<1/\sqrt8\). The center sign of YM-R70 is used with the axes ordered so that the side \(t\) does not enter it, and \(\kappa_a(0)\to0\) by (3) at period \(2t\). This is a paper derivation (**conjectured**). In the bare-coupling form, at \(\beta=c_0\log t\) the window has \(\beta\lambda\le c_0c(\log t)^{3/2}/(\sqrt{24}\,t^{5/2})\), so \(g_0^2\) grows at least like \(t^{5/4}(\log t)^{-3/4}\). Using the review's floating window values at \(\beta=\log t\) (\(\lambda\le1.5\times10^{-7}\) at \(t=100\), \(1.6\times10^{-9}\) at \(t=1000\)), \(g_0^2\gtrsim4.8\times10^3\) and \(3.8\times10^4\), and \(\sqrt{\beta/\lambda}\gtrsim5.5\times10^3\) and \(6.6\times10^4\) (floating point).

**Passages that conflate, with replacement text.** Line numbers refer to `notes/YM-R70-magnetic-response.md` at the revision named in its review. The full change is `ledger/evidence/YM-R71fix/YM-R70-wording.patch` (unified diff, four hunks). It was checked with `git apply --check` against that revision extracted with `git show`; applying it reproduces the edited file byte for byte. No other worktree or branch was modified.

1. *Result, line 9.* "Both tend to zero as \(t\to\infty\) if \(\beta=O(\log t)\). A center-sign estimate extends vanishing cost to spatial couplings of order \(\sqrt{\log t}/(t\sqrt F)\) with a sufficiently small constant, where \(F=3(2t)^3\)." Replace by: "Both tend to zero as \(t\to\infty\) if \(0<\beta\le c_0\log t\) for a fixed \(c_0\). A center-sign estimate shows that the time-direction cost tends to zero for spatial couplings \(|\lambda|\,t\sqrt F\le c\sqrt{\log t}\) with any fixed \(c<1/\sqrt8\), where \(F=3(2t)^3\); the remainder is \(O(t^{4c^2-1/2}\log t)\). For \(c<1/4\) the same estimates control the cost in all four axis directions of these boxes. The boxes are anisotropic, with bare coupling \(g_0^2=4/\sqrt{\beta\lambda}\to\infty\), and are not regulators of the construction. None of these statements is the seed, which asks for the cost in every axis direction at the regulator's own isotropic coupling, frequently along the regulator sequence at one fixed physical length." (Review findings 7 and 11(ii), (iii).)
2. *Full electric trace, line 70.* "\(0<\beta\le c\log t\) and fixed \(c>0\)" becomes "\(0<\beta\le c_0\log t\) and fixed \(c_0>0\)", so that \(c\) denotes only the window constant.
3. *Exact finite control, line 78.* After "does not follow from those properties alone" insert: "It is not even constant in \(t\) for one transfer: for \(b=1/2\) it is negative at \(t=1,2\) and positive for \(3\le t\le12\), and for the positive four-state transfer \(aI+(1-a)J/4\) with the same field it first becomes positive at \(t=4,7,15\) for \(a=1/4,1/2,3/4\)." (Finding 9; values rechecked below.)
4. *Interpolation to the physical action, line 84.* Before (4) insert: "Hold the temporal coupling \(\beta\) fixed, so that \(\kappa(\beta)\) below is the cost of the isotropic box, at spatial coupling \(\lambda=\beta\)." (Finding 11(i).)
5. *Same section, line 91.* "A sufficient test for the seed is that this **signed** integral be at most \(1/45-\kappa(0)\) on the regulator pairs required by the frequent-period criterion." Replace by: "At a pair (mesh, period) of the regulator sequence, with \(t\) equal to the fixed physical length \(L\) times the mesh denominator and \(\beta\) the regulator's coupling at that pair, the time-direction part of the seed is equivalent to this **signed** integral being at most \(1/45-\kappa(0)\). On the isotropic box the four axis costs coincide by a permutation of the axes, so this is then the whole condition at that pair. The seed `SeedAtScale` asks for it frequently along the regulator's filter, period index outside and mesh index inside (see the entry on R56 in `notes/YM-O09-claude-series-review.md`)." (Finding 8; "sufficient" becomes "equivalent", since (4) is an identity.)
6. *A uniform real-coupling estimate, line 113.* "Thus this calculation proves the seed on a growing sequence with three temporal and three nonzero, vanishing spatial couplings in this window." Replace by: "Thus \(\kappa\to0\), hence \(\kappa\le1/45\) for all large \(t\), in the time direction of the anisotropic boxes with temporal coupling \(\beta\le c_0\log t\) and spatial couplings in this window." followed by a new paragraph stating the four-axis consequence for \(c<1/4\) with the argument above, and ending: "These boxes are not regulators of the construction. Their bare coupling \(g_0^2=4/\sqrt{\beta\lambda}\) tends to infinity, and the statement is not the seed." (Finding 7, with the axis count added.)
7. *Not done, line 119.* Append: "The four-axis remark after (5) is a paper derivation without independent review. The large-\(t\) sign of \(\kappa''(0)\) for the Wilson transfer is not determined." (Finding 9, GAP.)

**Finite sign controls, rechecked.** The checker computes \(\kappa''(0)=2D_t-D_{2t}\) by direct matrix insertion, \(Z_n''(0)=n\sum_{k<n}\operatorname{Tr}(AK^kAK^{n-k})\), and asserts equality with the closed forms \(D_n=n(H_n+2nb^n)/(1+a^n+2b^n)\) (author's model) and \(D_n=n(H_n+2na^n)/(1+3a^n)\) (Potts). Outputs: author's model \(b=1/16\): \(-48248/67267\) at \(t=2\), \(-108378480992/1054430560747\) at \(t=4\), all negative for \(t\le12\); \(b=1/2\): \(-7904/7225\) at \(t=2\), \(30202624/19088161\) at \(t=4\), signs `--++++++++++`. These equal the values in the YM-R70 control file. Potts: first positive \(t=4,7,15\) for \(a=1/4,1/2,3/4\), as in the review.

## Not done / not checked

- No Lean work. Nothing in YM-R71, YM-R70 or this note is kernel-checked.
- Section C and the four-axis window constant \(c<1/4\) in section E are my paper derivations and have had no review. I did not test section C on a finite model.
- The Bessel ratio bound of YM-R16, on which every mark bound rests, was not rechecked here; both reviews checked it only in floating point.
- I did not rerun the reviews' programs or the author's `slabs.py`; the comparisons in section B are with their recorded outputs.
- The link targets `YM-R67b-electric-bridge-window.md`, `YM-R71-claude-review.md`, `YM-R71-claude-review-b.md`, `YM-R70-magnetic-response.md` and `YM-R70-claude-review.md` are not on this branch; they resolve once the corresponding branches are gathered.
- I did not read the PI request queue, so whether the two reviews' common structure comes from the request text is an inference.
- The packet's window closed at 22:00 UTC on December 6. A commit command on this branch waited about ten and a half hours for approval (from 16:17 to 02:47 UTC), so the 18:00, 20:00 and 21:40 checkpoints and the delivery time were missed; the work was finished after the approval.

## Questions for the strategist

1. Should the four-axis statement of section C be added to YM-R71 itself, after a review, so that the YM-R71 boxes satisfy the anisotropic analog of every clause of `SeedAtScale` except the coupling and the sequence?
2. The radius-60 form of the YM-R71 tail moves the first certified \(t\) at \(\beta=5\) from 3640 to 390. Is a finite comparison with R67b at \(t\) between 128 and 390 of any use to the program, given that both families lie at \(g_0^2>5\times10^4\)?
