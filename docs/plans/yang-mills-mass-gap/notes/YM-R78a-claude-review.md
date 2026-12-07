# YM-R78a review. The leading Wilson cycle term for width-one compact slabs

This is a review of `notes/YM-R78a-leading-cycle.md` and `ledger/evidence/YM-R78a/` at revision `4b36123`, a revision of another branch. Its hash changes when the branch is gathered. Reviewer: claude-r78 (Claude Opus 5.5), a model family distinct from the author's, for request R-29 of the PI. The reviewer's own blind calculation on the one-cell torus (`notes/YM-R78-su2-marked-slab.md`) was committed at `b1e5bad` before the YM-R78a branch was opened. The scope follows the PI's audit list: the vertex-gauge cycle support, the exterior square and nonnormal traces, coefficients versus the physical endpoint, the growing ratio of adjacent coefficients, and the isolated-square character tail.

## Result

1. **Verdict: `changes` (minor). No mathematical error was found.** Every step of the general argument was rederived: the cycle support, the exterior-square identity, the leading term \(2N_g\sum_{d\ge2}\rho_d^{gm}z^{gm}\), the next term at degree \(gm+1\), the cancellation of remote plaquettes and the open-square endpoint. Every number in the note and in its three control outputs was reproduced, by the author's scripts and by an independent Rust implementation.
2. **Where the geometries coincide** (one site, two self-loops, commutator plaquette, \(\beta=\lambda=1\), \(m=2\)): the YM-R78a value \(0.23702128682448\) equals the reviewer's \(c_2=0.2370212868244822\). The author's general degree-\(gm+1\) formula, specialized to that graph, gives the reviewer's independently derived \(c_3=0.1532243330260979\). For this graph the bracket is the commutator average \(\frac2\lambda\sum_{n\ge2}(\min(d,n)-1)I_n(\lambda)\), equal to \(0.32190\) at \(d=2\), not the single-face value \(\sum_j c_{2j+1}(\lambda)=0.13301\). At \(m=3\) the reviewer's transfer gives \([z^3]H_3=0.0556719\) and \([z^4]H_3=0.0537985\). These agree with \(4\sum\rho^3\) and with the author's \(2m\sum_{C,d}\rho^{gm}(\cdots)\) to the enclosure width. This confirms the degree-\(gm+1\) formula on a second graph, in which the plaquette is not the cycle.
3. **Isolated square, independently reproduced.** The values \(Z_2\), \(Z_4\), \(Z_4/Z_2^2\) and \(H_2(1)\in[1.7381558,1.7381559]\cdot10^{-5}\) agree, as do the degree-8 coefficient \(2.2157637758\cdot10^{-5}\) and the degree-9 coefficient \(5.8943992104\cdot10^{-6}\). The reviewer's code uses a different truncation argument (dimensions \(d\le12\), tail \(3.9\cdot10^{-54}\)).
4. **New on the same square:** the next coefficients are \([z^{10}]H_2=-1.3432\cdot10^{-5}\), larger in modulus than the leading one, and \([z^{11}]H_2=1.6603\cdot10^{-6}\). \(Z_{\rm double}\) has no zero in \(|z|<2.330859\) and two in \(|z|<2.330864\). \(Z_{\rm short}\) has none in \(|z|<2.528318\). The series of \(H_2\) about 0 therefore has radius in \([2.330859,2.330864]\), so a disk of radius two is zero-free for this square. On the reviewer's one-cell torus the radius is \(1.5214\) to \(1.5245\), and the radius-two disk fails.
5. **Coefficients versus the endpoint.** The note keeps the two apart correctly. The numbers show how far apart they are. On the square, the first two coefficients sum to \(2.81\cdot10^{-5}\), against \(H_2(1)=1.74\cdot10^{-5}\) (61 percent high). On the one-cell torus they sum to \(0.390\), against \(0.329\) at \(m=2\) (19 percent high), and to \(0.1095\), against \(0.09864\) at \(m=3\).
6. **Growing ratio.** The identity \([z^{gm+1}]/[z^{gm}]=m\times\)(a weighted average of the brackets) is correct. It is confirmed at \(m=2\) and \(m=3\) on the one-cell torus (ratios \(0.6465\) and \(0.9664\)) and at \(m=2\) on the square (\(0.2660\)). The factor \(m\) is the one carried by an \(m\)-th power: a per-slab ratio \(r(z)=\rho^gz^g(1+bz+\dots)\) gives exactly \(m b\) for \(r^m\), whatever its radius. The observation therefore rules out only a uniform bound on adjacent coefficients, which is what the note claims. It is no evidence against analyticity, and the note should say so.

## Labels

- Items 1 and 6, the rederivations: **conjectured**. These are paper proofs followed by one reviewer; there is no kernel check.
- The numbers in items 2–5: **reproduced**. They are exact rational or outward-rounded interval enclosures. The radii and zero counts are certified by interval Schur–Cohn or Rouché tests. The floating zero locations only locate.
- The author's three scripts were replayed byte-identically.

## Evidence

### E1. Replays

The three files were copied to a private folder with `git show 4b36123:<path>` and run there (Python 3, standard library):

    python3 -B cycle_control.py  | diff - control.txt          # identical
    python3 -B cycle_magnetic.py | diff - magnetic.txt         # identical
    python3 -B square_endpoint.py | diff - square-endpoint.txt # identical

### E2. Independent computation (Rust)

The program is `Rust/exact-transfer/examples/ym_r78_su2_slab.rs`, the reviewer's YM-R78 program with two added modes. Outputs are in `ledger/evidence/YM-R78a-claude-review/`.

    $B square 12 2    > square.txt     # isolated square, d <= 12, m = 2; under 1 s
    $B site 10 30 3   > site-m3.txt    # one-cell torus, three slabs, N = 10; about 1 min

Both modes use the marked transfer \(T(z)=M_z E(z)\) in the similarity form \((\Delta+zY)\,\operatorname{diag}(z^{e_j})\). They expand \(Z_m=\operatorname{Tr}T^m\) and \(Z_{2m}=\operatorname{Tr}T^{2m}\) as interval polynomials and take the formal logarithm. Zeros are certified by Schur–Cohn and by Rouché. For the square, \(V_{de}=\sum_{k}2kI_k(1)\) is a finite character sum. The truncation tail \(\sum_{d>12}\rho_d^4\) is bounded with \(I_d(1)\le e^{1/4}/(2^dd!)\), which differs from the author's ratio bound \(I_{d+1}/I_d\le1/(2(d+1))\). The program asserts \(V_{11}=2I_1(1)\) against the character formula.

| quantity | YM-R78a | reviewer |
|---|---|---|
| square \(Z_2\) | \(1.2795997555264922\) | \([1.279599755526483,1.279599755526501]\) |
| square \(Z_4\) | \(1.6373470744529570\) | \([1.637347074452908,1.637347074453004]\) |
| square \(Z_4/Z_2^2\) | \([0.9999826185930443,0.9999826185930444]\) | \([0.9999826185930006,0.9999826185930880]\) |
| square \(H_2(1)\) | \([1.7381558,1.7381559]\cdot10^{-5}\) | \([1.738155797,1.738155806]\cdot10^{-5}\) |
| square degree 8 | \(2.215763775763\cdot10^{-5}\) | \([2.2157637757057,2.2157637758206]\cdot10^{-5}\) |
| square degree 9 | \(5.8943992104207\cdot10^{-6}\) | \([5.894399210057,5.894399210785]\cdot10^{-6}\) |
| one site, degree 2 | \(0.23702128682448\) | \(0.2370212868244822\) (`b1e5bad`) |

New on the square at \(m=2\):

- \([z^{10}]H_2\in[-1.3431941208\cdot10^{-5},-1.3431941206\cdot10^{-5}]\).
- \([z^{11}]H_2\in[1.6602803982\cdot10^{-6},1.6602803986\cdot10^{-6}]\).
- Zero annuli: \(Z_{\rm short}\) (degree 10) has none in \(|z|<2.528318353\) and two in \(|z|<2.528323409\), at \(-2.26963\pm1.11408i\). \(Z_{\rm double}\) (degree 20) has none in \(|z|<2.330859108\) and two in \(|z|<2.330863770\), at \(-2.10112\pm1.00906i\).
- Lemma Z of YM-R78 gives \(|[z^k]H_2|\le(20\cdot2.5283^{-k}+20\cdot2.3309^{-k})/k\). Through degree 24 the partial sum encloses \(H_2(1)\) in \([1.738054,1.738258]\cdot10^{-5}\), which contains the direct enclosure.

One-cell torus, \(m=3\) (new; checks the YM-R78 conjecture \(c_m=4\sum_{p\ge1}\rho_p^m\) and the YM-R78a degree-\(gm+1\) formula):

- \([z^3]H_3\in[0.0556718649,0.0556718816]\); the closed form is \(0.05567187325349\).
- \([z^4]H_3\in[0.0537985000,0.0537985615]\); the closed form \(12\sum_p\rho_p^3(\langle\chi_{p+1}^2,V\rangle-\mu)\) is \(0.05379853073735\).
- The endpoint is \(H_3(1)\in[0.0986366203,0.0986366231]\).
- \(Z_{\rm short}\) (degree 9) has no zero in \(|z|<1.550893\) and one, real, in \(|z|<1.550924\).
- \(Z_{\rm double}\) (degree 18) has no zero in \(|z|<1.201430\) (certified). Its nearest floating zero is real, at \(-1.501787\); it is not certified at this truncation.

### E3. Audit of the general periodic cubic argument

*Vertex-gauge cycle support.* An invariant tensor at a vertex with exactly one nontrivial incident representation is zero, since \(\operatorname{Hom}(V_d,\mathbb C)=0\) for \(d\ge2\). So the support graph of a nonconstant state has minimum degree at least two and contains a cycle, of length at least \(g\). With exactly \(g\) edges and minimum degree two, it is that cycle. Degree-two intertwiners exist only for equal dimensions, and each is unique up to scale, so there is one state per \((C,d)\), namely \(\chi_d(U_C)\). All of this is correct, including self-loops counted twice and 2-cycles from parallel edges. The reviewer's one-site basis (`b1e5bad`) has exactly the two states \(\chi_d(x_1)\), \(\chi_d(x_2)\) of degree one in \(z\) for each \(d\).

*Cubic torus.* For \(L\ge5\), every 4-cycle is an elementary plaquette and no closed walk of length four winds. The script's counts (\(81,240,375,648\) four-cycles at \(L=3,4,5,6\); \(27\) triangles at \(L=3\)) were replayed. At odd \(L=5\) the straight winding cycles have length five, and there are \(3L^2=75\) of them. They form the degree-5 part \(U\) of \(\wedge^2E\). They contribute at degree \(5m\), which exceeds \(4m+1\) exactly when \(m\ge2\). This is why the magnetic formula needs \(m\ge2\). The note's argument (\(\operatorname{Tr}(US^{m-1})=0\)) handles it implicitly but never names \(U\).

*Exterior square and nonnormal traces.* \((\operatorname{Tr}B)^2-\operatorname{Tr}B^2=2\operatorname{Tr}(B\otimes B\,A_-)\) for trace-class \(B\), with \(A_-\) the antisymmetrizer. This uses only that \(B\otimes B\) is trace class, not normality, and \(\wedge^2(T^m)=(\wedge^2T)^m\). \(E(z)\) is a polynomial in \(z\) with trace-class coefficients, so \(\wedge^2E(z)=z^gS+O(z^{g+1})\) in trace norm. Products of two nonvacuum eigenvalues have degree at least \(2g\). No eigenvalue branch of the nonnormal \(T(z)\) is used. Correct.

*Degree \(gm+1\).* The degree-\((g+1)\) coefficient of \(\wedge^2T\) is \(U+(F\otimes I+I\otimes F)S\). On \(1\wedge\chi_d(U_C)\) the diagonal entry of \(F\otimes I+I\otimes F\) is \(\langle1,F1\rangle+\langle\chi_d,F\chi_d\rangle\), because \(\langle\chi_d,1\rangle=0\). Subtracting \(2\operatorname{Tr}S^m\cdot2m\langle1,F1\rangle\) from the expansion of \(Z_{2m}^{-1}\) gives the displayed bracket. Correct for every finite graph with \(m\ge2\). It is checked on two graphs (E2).

*Remote plaquettes.* For distinct elementary squares \(C\ne p\), each has a private edge. Conditionally on the remaining links, \(U_C\) and \(U_p\) are independent and Haar distributed. Hence \(\mathbb E[\chi_d(U_C)^2F_p(U_p)]=\langle1,F_p1\rangle\). Correct. The S3 two-face replay (local \(1/2\), remote \(0\)) passes.

*Isolated-square character tail.* For \(x=1\), comparing the series term by term gives \(I_{d+1}/I_d\le1/(2(d+1))\). Further, \(\|S-S_D\|_1=\operatorname{Tr}V(K-K_D)\le e\sum_{d>D}\rho_d^4\), and \(|\operatorname{Tr}S^n-\operatorname{Tr}S_D^n|\le n\,3^{n-1}\|S-S_D\|_1\). Weyl monotonicity justifies a one-sided correction. The nonnegative entries justify the entrywise propagation. All correct, and reproduced with a different tail argument (E2).

*Spaces of the finite controls.* The \(\mathbb Z_2\) check is a two-state flux-class transfer, the "2×2 replay". It asserts only the vanishing below degree 8 and the leading coefficient \(2u^8=1/128\); it does not test the degree-9 magnetic term. The compact square uses the SU(2) class functions of one holonomy. The note says that the numerical values belong to different groups. It should also say that the two controls test different statements.

### Requested changes

- **C1.** Result: replace "The result allows the magnetic coupling to equal β at the physical endpoint" with "The coefficient formula holds for every real λ, including λ=β; it is a statement about the Taylor germ at z=0, not about z=1."
- **C2.** After the ratio paragraph, add that the factor \(m\) is the \(m\)-th-power factor of a per-slab ratio. It is compatible with any radius, so the natural estimate is per slab (on \(\log\) of the transfer ratio), not on adjacent coefficients of \(H_m\). Optionally cite the computed radii: 2.3309 (square, \(m=2\)) and 1.5214–1.5245 (one-cell torus, \(m=2\)).
- **C3.** State next to the coefficient sections that the first two coefficients do not approximate the endpoint, even on these controls. On the square, \(c_8+c_9\) exceeds \(H_2(1)\) by 61 percent and \(|c_{10}|>c_8\).
- **C4.** In the cubic section, name the degree-5 part \(U\) at odd \(L\) (the \(3L^2\) straight winding 5-cycles). Say that \(m\ge2\) is what keeps it out of degree \(4m+1\).
- **C5.** Add the Labels and "Not done" sections of PLAN/06-AGENT-PROTOCOL.md §5. The general formulas are **conjectured**; the rational enclosures are **reproduced**.
- **C6** (optional). Record the one-site commutator bracket \(\frac2\lambda\sum_{n\ge2}(\min(d,n)-1)I_n(\lambda)\) as a second instance of the degree-\(gm+1\) formula, with \(c_3=0.1532243330\) at \(m=2\) and \(0.0537985307\) at \(m=3\).

## Not done / not checked

- No kernel check. No independent enumeration of the cubic-torus cycles beyond the replay of the author's counts.
- The 4D cubic box itself (\(L=5\), \(m=2\), 375 cycles) was not transferred numerically. Its coefficients are \(375\) times the single-cycle values by the remote-cancellation argument, which was followed on paper and checked only through the S3 two-face covariance.
- The zero-free radius of \(Z_{\rm double}\) at \(m=3\) on the one-cell torus is certified only to \(1.2014\). The floating nearest zero \(-1.50179\) needs a finer truncation.
- The "R74-type" remark (conformal factor to the power \(4m\)) was not audited.

## Questions for the strategist

1. On the square the germ is zero-free in a disk of radius 2.33; on the one-cell torus the radius is 1.52. Both are single cells. Is the next informative SU(2) control the \(2\times2\) periodic spatial torus at width one? It has 8 links, 4 plaquettes, shortest cycles of length 2 (pairs of parallel windings) and genuine plaquettes. There one could test whether the radius moves toward \([0,1]\), as in the \(\mathbb Z_2\) torus of YM-R73.

## Addendum, 2026-12-07 (request R-30): the author update and corrections to this review

The author update is the single commit `214bee9` on top of `4b36123`, which changes only `notes/YM-R78a-leading-cycle.md`. It was read with `git diff 4b36123 214bee9`. The evidence files are unchanged, so the replays of E1 still apply. This addendum was prepared by reading and pencil arithmetic; nothing was run.

**Verdict on `214bee9`: `accept`.** Each of C1–C6 is resolved. No author finding remains outstanding.

- **C1, resolved.** The Result now says the formula "holds for every finite real λ, including λ=β, as a Taylor expansion about z=0".
- **C2, resolved.** The ratio paragraph attributes the factor \(m\) to differentiating the \(m\)-th power of the per-slab transfer. It states that a bound on successive coefficients can fail even when the series converges at \(z=1\). The optional radii are not cited; they are not needed.
- **C3, resolved, and the author corrects this review.** The new comparison section gives the overshoots 61.39 percent (square, \(m=2\)), 18.57 percent and 10.98 percent (one-cell torus, \(m=2,3\)). Pencil check: \((2.21576378+0.58943992)/1.73815580=1.61390\); \(0.39024562/0.32912738=1.18570\); \((0.05567187+0.05379853)/0.09863662=1.10984\). It gives the ordering \(c_9<|c_{10}|<c_8\), which is correct: \(|c_{10}|=1.3432\cdot10^{-5}\) lies between \(c_9=0.5894\cdot10^{-5}\) and \(c_8=2.2158\cdot10^{-5}\). Its interval for \(c_{10}\), \([-0.000013431942,-0.000013431940]\), contains the reviewer's \([-1.3431941208,-1.3431941206]\cdot10^{-5}\).
- **C4, resolved.** For \(L=5\) the note now names the \(3L^2\) straight winding 5-cycles. The lifting argument is correct: a closed walk of length 5 that winds has lifted displacement \(\pm5e_i\), so all five steps lie along \(e_i\). Closed lifted walks have even length, so no non-winding walk of length 5 closes. For \(L>5\), winding needs at least \(L\) steps. The degree-5 states are orthogonal to the degree-4 states, so \(m\ge2\) keeps them out of degree \(4m+1\). The qualification is confirmed.
- **C5, resolved.** A Labels section (conjectured for the general formulas, reproduced for the enclosures) and a Not-done section are added.
- **C6, resolved, with the correct degrees.** The one-site bracket is derived through \(\mathbb E_Y\chi_n([X,Y])=\chi_n(X)^2/n\) and \(\int\chi_d^2\chi_n^2=\min(d,n)\). The note writes \([z^3]H_2=0.1532243330\) and \([z^4]H_3=0.0537985307\), both correct.

The final scope sentence changes "controls its leading coefficient only" to "controls its first two nonzero coefficients for positive couplings". This is correct: the degree-\(4m+1\) formula holds for every real \(\lambda\), and its positivity needs \(\lambda>0\).

**Slips in this review, corrected here** (the sections above are left as committed at `48dbdc8`):

1. Result item 4 says \([z^{10}]H_2\) is "larger in modulus than the leading one", and C3 says \(|c_{10}|>c_8\). Both are wrong. The correct ordering is \(c_9<|c_{10}|<c_8\), with \(|c_{10}|/c_8=0.606\) and \(|c_{10}|/c_9=2.28\). The same slip appears in this reviewer's tracker posts on item 49 (change 3) and item 13, and in the report to the executor.
2. C6 writes "\(c_3=0.1532243330\) at \(m=2\) and \(0.0537985307\) at \(m=3\)". The second number is the degree-4 coefficient \([z^4]H_3\). The degree-3 coefficient at \(m=3\) is the leading term \(4\sum_p\rho_p^3=0.0556718733\). E2 and Result item 2 have the degrees right.
3. Rounding direction of displayed certified bounds. A zero-free radius may only be rounded down, and a radius that contains zeros only up.
   - In E2, Lemma Z for the square uses \(2.3309\), rounded up from the certified \(2.330859108\); it should read \(2.3308\). The other radius, \(2.5283\le2.528318353\), is safe. The program itself used the unrounded certified radius, so the printed enclosure of \(H_2(1)\) through degree 24 is valid. Displayed inward as \([1.738054,1.738258]\cdot10^{-5}\), it should read \([1.738053,1.738259]\cdot10^{-5}\).
   - In E2 for the one-cell torus at \(m=3\), "no zero in \(|z|<1.201430\)" should read \(1.201429\) (certified \(1.201429764\)). "One, real, in \(|z|<1.550924\)" should read \(1.550925\) (certified \(1.550924216\)).
   - Two displays in the reviewer's own YM-R78 note had the same defect. "One zero in \(|z|<1.524470\)" and the radius interval upper end \(1.52447\) (certified \(1.524470254\)) are corrected in this commit to \(1.524471\) and \(1.52448\). The partial-sum enclosure \([0.3163,0.3423]\) is corrected to \([0.3163,0.3424]\).
   - The displays in Result item 4 (\(2.330859\), \(2.330864\), \(2.528318\)) and Lemma Z of the YM-R78 note (\(1.749995\), \(1.521424\)) round in the safe direction.

None of these slips affects a verdict or a conclusion of either note.
