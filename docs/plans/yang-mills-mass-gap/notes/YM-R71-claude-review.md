# YM-R71 review. Adversarial check of the temporal-slab cover bound

Review of [YM-R71](YM-R71-temporal-slabs.md) at the proof revision 196e1ab, together with the author's later one-line clarification that both copies of slab \(b\) on the double carry the same parameter \(z_b\). Reviewer: Claude Opus 5.5, a model family distinct from the author's. Picked up 2026-12-06 06:41 UTC; preliminary verdict committed 06:50 UTC; this is the final review.

## Result

1. **Verdict: accept with minor changes** (C1 to C5 below). No fatal flaw. Every step of the proof was rederived; none of the requested invalidation attempts succeeds against the hypotheses as stated.
2. The integral \(Z_n/a_0^{n|E|}=\operatorname{Tr}[(VK)^nP]=\mathbb E\prod_i(1+f_i)\) is exact. A square mark reads exactly four bridges, eight cut links and four vertex gauges, and its bridges end at the correctly gauge-transformed right cut. The exact maximal degrees are 40 (electric) and 86 (square), below the stated 152 and \(D=256\).
3. The deletion recursion (3), the zero-free disk \(|z|\le2\), the bound (4) and the tail (5) are correct. The decisive inequality \(2e\delta/(1-2e\delta D^2)<a/2\) holds in exact rationals with ratio \(4.5\times10^{-4}\).
4. The all-orders cancellation is correct and **requires** both the tie of the two copies and the identical slab list. In an exact \(\mathbb Z_2\) model, zeroing only one copy changes \(Z_{\mathrm{double}}/Z_{\mathrm{short}}^2\) by 0.09 to 0.53 percent, and a double whose second copy is reversed loses the cancellation at degree 2 with \(m=5\).
5. The constants and the finite SU(2) example (\(t=2^{16},\beta=5,\lambda=2^{-31}\), \(\kappa<2^{-750}\)) are confirmed in exact arithmetic. An explicit admissible constant is \(c=\log(1+\delta)/(2(1+\log(32/\delta)))\approx3.75\times10^{-9}\).
6. **Novelty.** In the family of R67b (all temporal orientations at \(\beta\), all spatial at \(\lambda\)) the window is new: \(\lambda\) may stay fixed at fixed \(\beta\), against R67b's \(o(t^{-2}(\log t)^{-1/2})\). At accessible sizes R67b remains stronger. R16, R18 and R19 concern a different family and are not comparable. On the isotropic line R71 is weaker than R19's strong-coupling window, and it does not supply R20's hypothesis.
7. **Sharp boundary.** Throughout the proved window \(|\lambda|\beta<3\log(1+\delta)/(4\log(32/\delta))\approx5.92\times10^{-9}\). In the anisotropic convention \(\beta_t\beta_s=16/g^4\) this means \(g^2>5.2\times10^{4}\) at every anisotropy. The isotropic line enters the window only for \(\beta\le3.79\times10^{-8}\). With pointwise-small marks no choice of constants passes \(|\lambda|\beta=O(1)\), whereas the isotropic running sequence has \(\lambda\beta=\beta^2\to\infty\).

## Labels

- Items 1 to 4, the proof steps, and the analytic statements of items 5 and 7 (the constant \(c\), the bound on \(|\lambda|\beta\), the isotropic edge): **conjectured** (natural-language proofs; R71's own proof is now followed line by line by a second model family; no kernel check, no human expert).
- Item 2 (exact degrees), item 3 (exact inequality), item 4 (\(\mathbb Z_2\) counterexamples to the weakened hypotheses), item 5 (the author's finite inequalities recomputed in exact rationals) and the replays: **reproduced**.
- The floating values in check B (optimal constant, the scan of the isotropic edge, the smallest certifying \(t\)) and the floating Bessel check C: **reproduced** in floating point, not enclosed. No conclusion of this review depends on them alone.
- Item 6: comparison with other notes whose own results are **conjectured**; the comparison is only as strong as those results.

## Evidence

### E1. Replays of the author's programs

From `ledger/evidence/YM-R71`, Python 3.10.12, standard library only, no network:

    python3 -B slabs.py > out1; diff out1 control.txt                       # no difference
    python3 -B replica_check.py > out2; diff out2 replica-control.txt       # no difference

Both programs tie the two copies. In `slabs.py` the double is evaluated as `trace_at(blocks*2, marks*2)`, so a zero in `marks[j]` zeroes both copies. In `replica_check.py` the single-cut test checks rank one and `tr(T^2) = tr(T)^2` for the same product \(T\). This agrees with the author's clarification and with the PI's note.

### E2. Reconstruction of the integral

Temporal links integrate to the gauge projection at every time step, so the normalized integral is \(\operatorname{Tr}[(VKP)^n]=\operatorname{Tr}[(VK)^nP]\). This uses centrality of \(k_\beta\), gauge invariance of \(V\) and \(P^2=P\). The positive trace-class transfer and cyclic kernel integral are those of `notes/YM-G02-C23-codex-2026-11-30.md`, opened at its second and third paragraphs. The symmetric factor \(M\,P F^*F P\,M\) there has the same cyclic trace. The kernel of \((VK)^wP\) from cut \(x\) to cut \(x'\) is \(\int dg\,(VK)^w(x,g\cdot x')\). With \(y=g\cdot x'\) the electric mass of the \(w\) steps on edge \(e\) is \(p_w(x_e^{-1}y_e)\), and the remaining path law is the product of independent bridges. \(V\) is evaluated at the slices \(s=0,\dots,w-1\), the left cut included, so each square mark reads the left cut and the interior of its four bridges. A bridge interior depends on its left endpoint, on \(x'_e\) and on \(g_v,g_w\) at the two ends of \(e\). Hence:

- an electric mark reads 2 cut links and 2 vertex gauges, and a square mark reads 8 cut links, 4 vertex gauges and 4 bridge variables;
- with independent per-slab gauges there is no global variable. The seam law weighted by \(\prod_e d_e(g)\) in R67b does not occur: its factors are the local electric marks.

The question whether a projection at **every** slab end is needed has a negative answer. One projection per circle also gives the same traces and the same factorization (check D1), because an open chain with free Haar ends absorbs an interior gauge integral by invariance of every slab kernel. The paper's insertion is valid and convenient.

### E3. Mark bounds and the dependency graph

The character expansion \(p_w=\sum_d d\rho_{d-1}^w\chi_d\) with \(\rho_{d-1}=I_d/I_1\), \(|\chi_d|\le d\) gives \(\|p_w-1\|_\infty\le(1+q)/(1-q)^3-1\). The bound \(\rho_{d-1}\le e^{-(d-1)\alpha}\) is R16's estimate \(r_k^2+(2k+1)r_k/\beta<1\) for the successive ratios with \(k\ge1\), opened at `notes/YM-R16-sheet-seed.md`, section "A uniform estimate for a single sheet". I rederived it by integrating the derivative of \(e^{\beta x}(1-x^2)^{k+1/2}\). The floating check C finds \(\max_{2\le d\le40}\rho_{d-1}e^{(d-1)\alpha}\) between 0.750 and 0.99998 for \(\beta\in[0.01,200]\). The bound is sharp to leading order as \(\beta\to\infty\).

The magnetic bound \(|f_{b,p}|\le e^{|\lambda|w}-1\) holds pointwise for either sign of \(\lambda\). The incidence counts 10, 18 and 4 and the degree bound 152 are correct. Exact enumeration (check A) on spatial sides 4, 5 and 6 with 4, 5 and 8 slabs gives maximal degrees 40 and 86 and the incidence counts exactly 10, 18 and 4.

### E4. Recursion and zero-free disk

Expectations of products factor over components of the induced graph, because non-adjacent marks read disjoint sets of independent variables. This gives the hard-core polymer form and the exact recursion (3), with \(N[C]\cap B\) removed. The induction removes at most \(|C|(D+1)-1\) further marks, each ratio costing at most \((1-a/2)^{-1}\le e^{a}\). The walk count \(D^{2(k-1)}\) is correct. Checked in exact rationals with \(e<272/100\):

\[
 \frac{2e\delta}{1-2e\delta D^2}\Big/\frac a2 = 4.475\times10^{-4}<1 .
\]

The logarithm is the sum of principal logarithms of the ratios, analytic on a neighborhood of \(|z|\le2\), and real on \([0,1]\) because \(1+zf_i>0\). Hence (4) holds; the sharper \(|\log Z(B;z)|\le|B|/(D+1)\) is also available.

### E5. The cancellation and the invalidation attempts

With the tie, setting \(z_b=0\) on both copies replaces both copies of slab \(b\) by the constant kernel. The double then splits into two open chains on disjoint cut and slab variables. Both carry widths \(w_{b+1},\dots,w_{b-1}\) and parameters \(z_{b+1},\dots,z_{b-1}\), so \(Z_{\mathrm{double}}|_{z_b=0}=(Z_{\mathrm{short}}|_{z_b=0})^2\) as polynomials. Formal logarithm commutes with the substitution, every monomial of \(F=2\log Z_{\mathrm{short}}-\log Z_{\mathrm{double}}\) contains every \(z_b\), and specialization \(z_b=z\) is a ring homomorphism. The attempts requested by the PI:

- **Seam crossing.** No placement or translation count is used, so supports crossing either seam are covered by the polynomial identity.
- **Repeated marks.** Repeated labels in the cumulant expansion are coefficients of the same formal logarithm.
- **Global gauge variable.** None exists in the representation (E2).
- **Unequal widths.** Irregular widths are harmless when the double repeats the identical cyclic list. With a different list on the second copy the argument fails: check D4 (second copy reversed) gives a nonzero defect at degree 2, although both lists give the same value at \(z=1\).
- **One copy zeroed.** Without the tie the hyperplane identity is false: zeroing only the first copy leaves one open chain of \(2m-1\) slabs (check D2).
- **Normalized omitted factors.** \(Z(B;0)=1\); the per-link factors \(a_0\) and the shifts of the plaquette action cancel between \(Z_t^2\) and \(Z_{2t}\).

### E6. The tail and the finite example

\(|[z^k](2\log Z_{\mathrm s}-\log Z_{\mathrm d})|\le 2M2^{-k}+2M2^{-k}\), summed over \(k\ge m\), gives (5). The lower bound uses \(\rho_{d-1}>0\), so \(V^{1/2}KV^{1/2}\ge0\) on the gauge-invariant space. With \(L=\log(32/\delta)\), \(\operatorname{asinh}x\ge x/\sqrt{1+x^2}\) gives \(\ell\le L(2\beta+3)/3+1\le(L+1)(1+\beta)\). Hence \(|\lambda|\le c/(1+\beta)\) with \(c=\log(1+\delta)/(2(L+1))=3.7533\times10^{-9}\) implies (2). The proof gives \(\kappa\to0\) whenever \((1+\beta)\log t=o(t)\), more than the stated \(\beta=O(\log t)\). Finite example, exact (check B): \(\sqrt{1.09}<21/20\), so \(e^{-\alpha}<3/4\). Also \(m=819\), last slab 96. The electric bound is \(2.67\times10^{-3}\delta\) and the magnetic bound \(0.492\,\delta\). Finally \(8M=88522754275594469376<2^{69}\), so \(\kappa<2^{-750}\).

### E7. Independent Rust checks

Source `ledger/evidence/YM-R71-claude-review/src/main.rs`, offline crates `num-bigint`, `num-rational`, `num-traits`; rustc 1.97.1. From that directory, with a scratch directory in BUILD:

    cargo run --offline --release --target-dir "$BUILD" > "$BUILD/out.txt"
    diff "$BUILD/out.txt" review-control.txt                                  # no difference; 41 s

The \(\mathbb Z_2\) model (one spatial square, four temporal walls, \(u=1/2\), spatial weight \(1/3\), widths (2,3,2,2,3)) is coded independently of the author's. Each slab kernel enumerates every interior bridge path, asserts that the path mass equals \(p_w\), and averages over all 16 vertex gauges. The decisive outputs:

- D0: the slab traces at \(z=1\) equal \(\operatorname{Tr}[(VKP)^{12}]\) and \(\operatorname{Tr}[(VKP)^{24}]\) of the fine 16-state projected transfer, \(Z_{\mathrm{short}}=163327169054793252017/149587343098087735296\), the author's value. Without any projection the trace is \(163549699122708610225/149587343098087735296\).
- D1: one projection per circle gives the same traces, and every tied single cut factorizes.
- D2: tied cuts factorize for all five slabs. Zeroing only the first copy gives \(Z_{\mathrm{double}}/Z_{\mathrm{short}}^2=1.00403,\ 0.99545,\ 1.00088,\ 0.99776,\ 1.00534\).
- D3: the first nonzero coefficient of \(2\log Z_{\mathrm s}-\log Z_{\mathrm d}\) is at degree 5 and equals \(11175723008/6731656365763916015625\), the author's value. Along \(z_b=c_bz\) the degree-5 coefficient divided by \(\prod_bc_b\) is the same number, so it comes only from \(z_0z_1z_2z_3z_4\).
- D4: second copy reversed, defect \(-1072462709149696/10770650185222265625\) at degree 2. Second copy rotated by two, the windows of length at most four agree with the short list and the first defect is at degree 5, with a different value.
- D5: at spatial weight 0 the first coefficient is \(2u^{4t}=1/140737488355328\) at degree 20.

### E8. Comparison with R16 to R20 and R67b

Opened in this session: the R16, R17, R18, R19 and R20 notes on this branch, and the two R67b notes on the author's branch (the linked-tube note and the electric-bridge note).

| note | coupling family | window at \(\beta\asymp\log t\) | relation to R71 |
|---|---|---|---|
| R16 | one strong temporal plane, others zero | sheets only | different family |
| R18 | one strong plane, five orientations at \(\lambda\) | \(\lambda\lesssim n^{-3/2}\) | different family; neither contains the other |
| R19 | same as R18 | \(\lambda\lesssim n^{-3/8}\) | different family |
| R19, last section | isotropic, small \(\beta\) | \(\beta\le\log(301/300)/2\approx1.66\times10^{-3}\) | contains R71's isotropic slice \(\beta\le3.79\times10^{-8}\) |
| R20 | Fisher zeros in R18's family | hypothesis only | R71's disk is in the mark activity \(z\), not a coupling; it does not supply R20's hypothesis |
| R67b | all temporal at \(\beta\), all spatial at \(\gamma\) | \(\gamma=o(t^{-2}(\log t)^{-1/2})\) | same family; R71 is asymptotically larger by a factor of order \(t^2(\log t)^{-1/2}\) |

At \(\lambda=0\) R71 adds nothing to R67b's electric estimate. R67b's bounds carry the spatial volume in an exponent or variance, which forces a window shrinking with \(t\). R71 cancels the extensive part exactly and pays only \(8M2^{-m}\), which is why its window is volume-independent. At accessible sizes R67b is stronger. Its example certifies \(\kappa<1/80\) at \(t=128,\beta=5,\gamma=2^{-21}\), where R71 has \(m=1\) and no estimate. R71 first certifies \(\kappa<1/45\) at \(\beta=5\) from \(t=3640\) (\(m=56\), \(\lambda\le1.16\times10^{-9}\)) with the slab length of (1) (floating, check B). The paper itself makes no comparison claim, so nothing is overstated. The tracker summary's "larger window" is correct in the asymptotic sense and within R67b's family only.

### E9. The boundary against the isotropic physics

Since \(\ell\ge L/\alpha\) and \(\beta\alpha=\beta\operatorname{asinh}(3/(2\beta))<3/2\), every point of window (2) satisfies

\[
 |\lambda|\,\beta\le\frac{\log(1+\delta)\,\beta\alpha}{2L}<\frac{3\log(1+\delta)}{4\log(32/\delta)}=5.9237\times10^{-9},
\]

and the supremum is approached as \(\beta\to\infty\) (floating scan, check B). With \(\beta_t=4\xi/g^2\), \(\beta_s=4/(\xi g^2)\) one has \(\beta_t\beta_s=16/g^4\), so the window lies in \(g^4>2.7\times10^{9}\) for every anisotropy \(\xi\). It is a strong-coupling statement in the Hamiltonian sense.

The isotropic line \(\lambda=\beta\) meets the window exactly for \(\beta\le\log(1+\delta)/4\approx3.785\times10^{-8}\). Indeed \(\ell(\beta)\le2\) iff \(\operatorname{asinh}(3/(2\beta))\ge L/2\), that is \(\beta\le2.0635\times10^{-4}\). On that range the isotropic condition \(\beta\le\log(1+\delta)/(2\ell)\) holds up to \(\log(1+\delta)/4\), the case \(\ell=1\) only below \(1.4194\times10^{-8}\). For \(\ell\ge3\) it would need \(\beta\le\log(1+\delta)/6<2.0635\times10^{-4}\), which is impossible. The floating scan and a separate `bc -l` evaluation of these thresholds agree.

The limit is structural, not a matter of constants. Small electric marks need \(4\rho_1^w\le\sup|p_w-1|\le\delta\), and R16 gives \(\rho_1\ge1-3/(2\beta)\), so \(w\gtrsim(2\beta/3)\log(4/\delta)\). Small magnetic marks need \(|\lambda|w\le\log(1+\delta)\), since \(e^{|\lambda|w}-1\) is attained on aligned slices. Hence \(|\lambda|\beta\lesssim\delta/\log(1/\delta)\). A criterion that uses only \(|f_i|\le\delta\) and the maximal degree cannot allow \(\delta\) much above \(1/(eD)\) (Shearer's bound for dependency graphs, from memory, unverified), and here \(D\ge86\) exactly. The isotropic running sequence needs \(\lambda\beta=\beta^2\to\infty\). This is the competition stated in the paper's last section, made quantitative.

### Requested changes

- **C1.** Add a comparison paragraph with the content of E8, including the finite-size crossover with R67b and the inclusion of the isotropic slice in R19's window.
- **C2.** Replace "At increasing temporal coupling the proved window shrinks" by the parametrization-free bound of E9 and its structural reason.
- **C3.** State the explicit constant \(c=\log(1+\delta)/(2(1+\log(32/\delta)))\) and the inequality \(\ell\le(1+\log(32/\delta))(1+\beta)\) that yields it.
- **C4.** Bring the clarification that both copies share \(z_b\) into the revision under review. Add one sentence that the tie and the identical list are necessary, citing the \(\mathbb Z_2\) counterexamples D2 and D4.
- **C5** (optional). Relax \(\beta=O(\log t)\) to \((1+\beta)\log t=o(t)\). Mention that the sharper bound \(|\log Z|\le|B|/(D+1)\) and the exact degrees 40 and 86 are available.

## Not done / not checked

- No kernel check; the Lean formalization of the polymer induction and the bridge representation is open.
- The Bessel check C is floating and not enclosed; it supplements, not replaces, the analytic R16 bound.
- The measurable selection of bridges was accepted at the level of standard probability. It is not needed for the expectation identities, which follow from conditional independence given endpoints.
- No literature search. Convergent strong-coupling expansions for lattice gauge theory at small isotropic coupling are classical (Osterwalder and Seiler, 1978, from memory, unverified). I expect analogous results for the Hamiltonian strong-coupling regime that R71 occupies (from memory, unverified). R71's novelty is established here only relative to the program's notes.
- The S3 program was replayed but not reimplemented; only the \(\mathbb Z_2\) model has an independent second implementation.
- A second critic on a distinct branch was not started.

## Questions for the strategist

1. Should a literature check (YM-R series) determine whether the Hamiltonian strong-coupling window \(\lambda\beta\ll1\) with full-trace cover control is already in the constructive literature before R71 is described as new outside the program?
2. Any extension toward isotropy must replace pointwise-small magnetic marks by a reference law that absorbs \(O(1)\) spatial action per slab, as the paper's resume section says. The degree-\(m\) cancellation is algebraic and holds at every \(\lambda\); what fails at large \(\lambda w\) is the analytic tail. Should the next packet first measure, in the \(\mathbb Z_2\) or S3 model, the zero-free radius in \(z\) of the exact short and double slab polynomials as \(\lambda w\) grows, since (5) needs that radius to exceed one uniformly in volume?
