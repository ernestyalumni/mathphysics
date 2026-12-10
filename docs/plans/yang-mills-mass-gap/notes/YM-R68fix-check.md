# YM-R68fix check: the corrected lift identity of the November block density (R-21)

Distinct checker (Claude Opus 5.5, session `claude-r68fix-check`) of the author diff `d18ba44..7383ba5` (commits `fec25a5`, `3e3624d`, `f4aabb5`, `2d55212`, `7383ba5`), which corrects `notes/YM-R68-blocked-box-comparison.md` (Result 9, E2, E5, E7, E8(a), new E9) and adds `ledger/evidence/YM-R68fix/`. The author and the checker are of the same model family, so the label **verified** is not available; a different-family pass is still open.

**Verdict: accept with changes.** Every result of the diff was reproduced or checked. The requested changes (findings 5, 7, 8) concern precision of wording; none changes a stated result.

## Result

1. The author's witness rebuilds offline and its output is byte-identical to the committed file. Independent code of the checker, which shares nothing with the witness, recomputes $K=9/8$, $K^2=81/64$, $\tilde K=65/64$ (connected double cover) and $81/64$ (trivial double cover). It confirms $K^2-\tilde K=2\eta^nV_C$ in 2016 cases ($\eta=1/2,1/3,2/5,3/4$; $n=3,\dots,8$; every output $V$) by three methods: brute force over tags, the $2\times2$ transfer matrix, and the closed form $K=1+\eta^nV_C$, $\tilde K=1+\eta^{2n}$.
2. `LiftFactor.lean` replays offline against the compiled November `YM.RG.Block` with output byte-identical to `LiftFactor-check.txt`. The axioms are propext, Classical.choice and Quot.sound. Unfolded, `density_lift_pow` states exactly the note's claim: the cover density of the same patch and kernel at the pulled-back pair equals $K(U,V)^{\mathrm{degree}}$ whenever `usesMin` holds at every coarse site of $U$, for every cubic cover $c\mid c'$, with no hypothesis on `usesBest` or `Branches`. A probe file proves that `degree` is the index of the cover ($c^4\cdot\mathrm{degree}=c'^4$) and that the hypothesis is satisfiable for every step datum (the trivial configuration is on the minimizing branch at every site). So the theorem is not vacuous.
3. The false sentence occurred only in E2 (Block.lean row) and E7, with one dependent "Not done" item; all three are corrected, and no other file of the branch uses it. Results 1–8 do not use the lift identity: E3 rests on `push_integral` alone, and E8 concerns $\delta_k$ over all of $\mathrm{Config}(B_2)$.
4. The paper proof of E9.2 is correct, and so is the seam-cut bound E9.4(i). The bound holds exactly on 22 random tag models of the checker's choosing (3×3 and 4×3 tori, two and three tags, every edge coupling). So does the step of its proof: after the seam tables are replaced by their minima, $\tilde K'=K'^2$ exactly. The hypothesis of E9.2 is "every closed walk of $\Gamma$ lifts to a closed walk", not "nothing winds". A coupled cycle of homology class $(2,1)$ on the $2\times5$ torus satisfies $\tilde K=K^2$ exactly under the time double cover. It fails under the space double cover and under the time triple cover.
5. The hypothesis of E9.2 is sufficient but not necessary. With two tags on a single coupled winding cycle it is necessary, since $K^2-\tilde K=2C^2\det M$ and $\det M=\prod_e\det(D_eA_e)\neq0$. With three tags it is not: a coupled winding 2-cycle with positive tables $A=\mathrm{circ}(2,4,1)$ and $B=\begin{pmatrix}2&2&1\\2&1&1\\1&1&1\end{pmatrix}$ gives $K=28$ and $\tilde K=784=K^2$, because $e_2(AB)=0$.
6. The cycle bounds E9.4(ii) follow from the Birkhoff statements (B1)–(B2) below, and hold on 3000 random cycles with two and three tags. Those statements are cited from memory and need verification. Avoiding (B2) and the condition $(k-1)r<1$, one also has $|\log(\tilde K/K^2)|\le\Delta(M)\le\min_e 2\log\rho_e\prod_{f\ne e}\frac{\rho_f-1}{\rho_f+1}$.
7. In E9.5, the null-set claim needs a Haar measure without atoms, that is, an infinite (for a closed subgroup of a unitary group, positive-dimensional) $G$. The description of `purchased` omits its hypotheses. Neither point affects "results 1–8 stand".

## Labels

- 1: **reproduced** (byte-identical rerun; independent exact recomputation by three methods).
- 2: **kernel-checked** for the author's `R68fix.density_factor`, `density_of_minimizing`, `fiber_card`, `density_lift_pow` (replayed) and for the checker's `R68fixCheck.degree_mul`, `R68fixCheck.usesMin_one`, `R68fixCheck.lift_pow_at_one`.
- 3: **source-claims** for what the note's own text and the pinned source say (opened in this session); that results 1–8 are unaffected is a reading.
- 4: **conjectured** for E9.2 and E9.4(i) as theorems (paper proofs, followed line by line by the checker); **reproduced** for the finite instances (exact integer arithmetic, brute force and transfer matrices agreeing).
- 5: **reproduced** for both statements: exact integer arithmetic for the counterexample, and the algebraic identity checked exactly on 1500 instances. The two-tag necessity is an elementary identity, **conjectured** under the program standard.
- 6: **conjectured** (paper argument resting on (B1), (B2), cited from memory); the numerical checks are floating point and are not a proof.
- 7: **source-claims** (`purchased` opened at the pin).

## Evidence

Pins: November source `c1bb5a5` (`lean/` below); compiled replay of its existence closure and Mathlib packages as in the executor rules (private paths, not recorded here). Source locations opened in this session: `YM/RG/Block.lean:17–74,118–131,141–158`; `YM/RG/Patch.lean:96–179`; `YM/RG/Measurable.lean:127–144`; `YM/Gauge/MatrixGroup.lean:27–30,116–136`; `YM/Lattice/Site.lean:17–51`; `YM/Lattice/Subdivision.lean:18–25,51–60`; `YM/Lattice/Path.lean:50,103–105,222–223`; `YM/Push/STATIONARY_UNIFORM/FrameMin.lean:44–53`; `YM/OPE/Compatible/Minuet/Rotor.lean:133–140`; `YM/Integration/WilsonRegisteredRectangleFrameHeat.lean:15–29`. Review files opened by blob: note `ee7628043d4a` (A-1 and "Comparison with the independent audit YM-R68"), `LiftKernel.lean` `5f6f1ab07d5d`, `stack_check.rs` `34b798823dc1` (line 417 is `tag_cover_density`), `stack_check.txt` `efada51e4dde` (last line: 9/8, 81/64, 65/64). R68b author note `notes/YM-R68b-one-block-cover.md`, blob `b232467bb76b`, formulas (1)–(2).

**(a) Witness.** `cargo build --release --offline -j1` in `ledger/evidence/YM-R68fix/winding` (build output outside the repository), then `ym-r68fix-winding > out`. `cmp out ledger/evidence/YM-R68fix/winding-output.txt`: identical; SHA-256 `3fd0c7dbdbf39b2942fae8ecf3d92d814a5200e88e4c5f698657fbeea8fcbc24` for both. Wall time 81.0 s, one thread, 3.7 MB resident, exit 0, "all checks passed".

The checker also read the witness source. Part B models `frame`, `frameMass`, `connector`, `bondCost`, `best`, `usesBest`, `predict`, `predictorMass` and the normalized noise of Block.lean/Patch.lean faithfully for $G=\mathbb Z_2$. It uses centered axial frames, so the source's factor $(\mathrm{axial}\ t\ \mathrm{center})^{-1}$ is one, and it makes all tags eligible except in B7. The test `trivially_covered`, which compares component counts of $\pi^{-1}(\Gamma)$ and $d\cdot\#$components of $\Gamma$, is a correct criterion for a trivial restricted covering.

**(b) Independent recomputation.** `cargo build --release --offline -j1` in `ledger/evidence/YM-R68fix-check/cyclecheck`, then `ym-r68fix-check` (60 s, one thread, 2.8 MB). [Source](../ledger/evidence/YM-R68fix-check/cyclecheck/src/main.rs) · [Output](../ledger/evidence/YM-R68fix-check/cyclecheck-output.txt). Decisive lines:
```text
eta = 1/2, n = 3, V = 1: K = 9/8, K^2 = 81/64, K~(connected) = 65/64, K~(trivial) = 81/64, K^2 - K~ = 1/4
eta = 1/2, n = 3, V = (-1,1,1): K = 7/8, K^2 = 49/64, K~(connected) = 65/64
2016 cases (eta = 1/2, 1/3, 2/5, 3/4; n = 3..8; every V in {+1,-1}^n): brute force = transfer = closed form;
trivial cover gives K^2 exactly; K^2 - K~(connected) = 2 eta^n V_C in every case
base 3x3, k = 2: 8 models ... bound holds in all; cut model gives K~' = K'^2 exactly; max |log(K~/K^2)| / (2 log rho_F) = 0.0120
base 4x3, k = 2: 8 models ... max ... = 0.0037        base 3x3, k = 3: 6 models ... max ... = 0.0055
time double cover (4x5): K~ = K^2 exactly in 8/8      [coupled (2,1) cycle on the 2x5 torus]
space double cover (2x10): K~ != K^2 in 8/8           time triple cover (6x5): K~ != K^3 in 8/8
k = 2: note's bound (1+r^2)/(1+r)^2 <= K~/K^2 <= (1+r^2)/(1-r)^2 holds in all 1500 instances
       exact: K^2 - K~ = 2 det M = 2 prod_e det(D_e A_e) in all; K~ != K^2 in all 1077 instances whose every edge couples
k = 3: note's bound (1-2r^2)/(1+2r)^2 <= K~/K^2 <= (1+2r^2)/(1-2r)^2 holds in all 1500 instances with 2r < 1
       |log(K~/K^2)| <= Delta(M) <= min_e 2 log(rho_e) prod_(f!=e) tau_f in all; max ratio to the last bound = 0.0973
2 x 1 torus, coupled time 2-cycle (circ(2,4,1), [[2,2,1],[2,1,1],[1,1,1]]): K = 28, time double cover K~ = 784 = K^2, time triple cover K~ = 21805 != K^3 = 21952
```
Partition functions are exact (own base-$2^{32}$ naturals, brute force over all tag fields cross-checked against transfer matrices, and against the transposed transfer matrix for the $2\times10$ cover). Eigenvalues, $\Delta$ and logarithms in part [4] are floating point.

**(c) Lean.** `docker ps` showed no `ym-lean` container. `bash ledger/evidence/YM-R68fix/check.sh <packages> <november-replay>` (offline, `--network none`, one CPU): 5.8 s, output byte-identical to `ledger/evidence/YM-R68fix/LiftFactor-check.txt`. Then `bash ledger/evidence/YM-R68fix-check/check.sh <packages> <november-replay>` compiles the author's file and [Probe.lean](../ledger/evidence/YM-R68fix-check/Probe.lean). Output: [Probe-check.txt](../ledger/evidence/YM-R68fix-check/Probe-check.txt). It prints the elaborated statement
```text
@R68fix.density_lift_pow : ∀ {G} {c f c' f' : Side} (S : StepData c f) (hsz : ↑f' = ↑c' * ↑S.patch.L)
  (hc : ↑c ∣ ↑c') (hf : ↑f ∣ ↑f') (β : ℝ) (U : Config G f) (V : Config G c),
  (∀ (x : Site c), S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) U)) →
    (coverStep S c' f' hsz).density β (pullback hf U) (pullback hc V) = S.density β U V ^ degree hc
```
and the bodies `coverStep S c' f' hsz = ⟨S.patch, S.kernel, hsz⟩`, `pullback h U e = U (reduce h e.1, e.2)`, `reduce h x i = ZMod.castHom h _ (x i)`, `degree h = #{x | reduce h x = 0}`, together with `StepData.density`, `likelihood`, `noise` and `Patch.usesMin` as in the pinned source. The probe proves:
- `degree_mul : n^4 * degree h = m^4`;
- `usesMin_one : usesMin` at every site for the configuration `fun _ => 1`, from `chord_one` and `frame_cut_pos`;
- `lift_pow_at_one`, the instance of `density_lift_pow` at that configuration.

Every printed axiom list, the author's and the probe's, is `[propext, Classical.choice, Quot.sound]`.

**(d) The corrected statements.**
- *Coverage.* `git grep -n -i "frame-tag ties\|away from frame" 7383ba5 -- docs` finds only the two correction notices. No other file of the branch states the identity.
- *E9.1.* The factorization follows from `Fintype.prod_sum` over bond choices, since a bond tag enters only its own edge (Block.lean:44–46, 63–67). It is kernel-checked as `density_factor`. The ratio bound $\log\rho_e\le\beta\,\mathrm{penalty}\,(\sup\mathrm{price}-\inf\mathrm{price})$ needs $\beta\ge0$ (otherwise $|\beta|$).
- *E9.2.* Steps 1–4 were followed. Non-effective sites sum out. Edges with a non-effective endpoint are of product form on the tags of positive mass. The residual model is a product over components of $\Gamma$. Triviality of the restricted covering of each component is equivalent to the hypothesis, also for multigraphs: tori of side 2 have double edges, and tori of side 1 have self-loops. The assumption that site masses sum to one is not needed, since a site of total mass zero makes both sides zero.
- *E9.4(i).* Write $K'$, $\tilde K'$ for the densities with each seam table replaced by its minimum. Then $K'\le K\le K'\prod_F\rho_e$ and $\tilde K'\le\tilde K\le\tilde K'\prod_F\rho_e^{\,d}$, and $\tilde K'=K'^d$ by E9.2. This gives $|\log\tilde K-d\log K|\le d\sum_F\log\rho_e$.
- *E9.4(ii).* For $k=2$, $q$ is real and $g(q)=(1+q^2)/(1+q)^2$ has $g'(q)=2(q-1)/(1+q)^3<0$ on $(-1,1)$. So $|q|\le r$ gives exactly the stated interval. For general $k$, $|\sum q_i^2|\le(k-1)r^2$ and $|\sum q_i|\le(k-1)r$ give the stated interval. If the tag counts $k_x$ differ along the cycle, $k$ should be $\min_xk_x$.
- *Results 1–8.* E3 uses only `push_integral` (Push.lean:37–43, cited by the note). The lift identity enters none of results 1–8.

**(e) Birkhoff citation.** It needs verification: it is marked "from memory, unverified", and under the protocol a remembered reference cannot support a result. For a matrix $A$ with positive entries put $\Delta(A)=\max_{i,j,p,q}\log\frac{A_{ip}A_{jq}}{A_{iq}A_{jp}}$ and $\tau(A)=\tanh(\Delta(A)/4)$. The statements needed are:
- (B1) Birkhoff's contraction theorem. For positive vectors $x,y$ and Hilbert's projective metric $d_H$, $d_H(Ax,Ay)\le\tau(A)\,d_H(x,y)$. Hence $\tau(AB)\le\tau(A)\tau(B)$, and $\Delta(AB)\le\tau(A)\Delta(B)$ because $\Delta(B)$ is the $d_H$-diameter of the image cone.
- (B2) Every eigenvalue $\lambda\neq\lambda_0$ of $A$, complex ones included, satisfies $|\lambda|\le\tau(A)\lambda_0$, where $\lambda_0$ is the Perron root.
- (B3), elementary. $\Delta(DAD')=\Delta(A)$ for positive diagonal $D,D'$.
- (B4), elementary. If the entries of $A$ lie in $[m,\rho m]$, then $\Delta(A)\le2\log\rho$ and $\tau(A)\le(\rho-1)/(\rho+1)$.

E9.4(ii) uses (B1)–(B4): $|q_i|\le\tau(M)\le\prod_e\tau(A_e)\le r$. The checker's alternative bound uses only (B1), (B3) and (B4), together with the elementary inequality $|\log(\mathrm{tr}M^2/(\mathrm{tr}M)^2)|\le\Delta(M)$, which holds term by term because $M_{ab}M_{ba}/(M_{aa}M_{bb})$ is a cross ratio. Candidate sources, from memory and unverified: G. Birkhoff, "Extensions of Jentzsch's theorem", Trans. AMS 85 (1957); E. Seneta, *Non-negative Matrices and Markov Chains*, 2nd ed., Section 3.4.

**Findings (numbered).**
1. Witness: reproduced byte for byte. No change.
2. Toy and identity $K^2-\tilde K=2\eta^nV_C$: reproduced independently by three methods, also for $\eta\ne1/2$. No change.
3. Lean: the statement means what the note says, the hypothesis is satisfiable, and the exponent is the index $(c'/c)^4$. No change. The probe may be cited if the author wishes to record non-vacuity.
4. Coverage of the correction and "results 1–8 stand": confirmed. No change.
5. *Change (wording).* State in Result 9 and E9.2 that the condition is sufficient, not necessary. The full statement is: `usesMin` at every site suffices (kernel-checked), and the coupling-graph condition suffices; for two tags on a single coupled winding cycle the identity fails necessarily; for three tags it can hold on a twisted cycle (finding [5] of the check output). This is the precise answer to R-21's "exactly which hypothesis". Optionally drop the unnecessary mass-sum assumption in E9.2.
6. Seam-cut bound: proof correct, reproduced on independent examples, far from tight (at most 1.2% of the allowance on the checker's models, 1.8% on the author's). No change.
7. *Change (citation and scope).* E9.4(ii) should name (B1), (B2) explicitly as the needed statements. It should note that (B2) is needed for complex eigenvalues when $k\ge3$; 148 of the checker's 1500 three-tag instances have a complex subdominant pair. It should also note that in the source $k=|\mathrm{eligible}|$ can be as large as $|\mathrm{Points}|\cdot|\mathrm{Order}|$, so $(k-1)r<1$ is restrictive. The $k$-free bound of Result 6 may be preferable; it is **conjectured** under the same citation of (B1).
8. *Change (precision).* (a) E9.5's null-set sentence needs a gauge group with atomless Haar measure (positive dimension). `Gauge` is any closed subgroup of a unitary group, finite ones included, and for finite $G$ the lifted configurations have positive mass. Say "for $G=SU(N)$" or "for positive-dimensional $G$". (b) `purchased` (WilsonRegisteredRectangleFrameHeat.lean:25) assumes `simple : G.Simple`, `gate : posted R` and the growth condition `slow`; "holds for all large $m$" should list them. (c) The other cited conditions are correct: `minimizing_used` (FrameMin.lean:44,47, in the closure) and `approves` (Rotor.lean:136, under `Branches`, outside the closure). The † marks are right: the replay library has `FrameMin.olean` but neither `Rotor.olean` nor `WilsonRegisteredRectangleFrameHeat.olean`.
9. Comparison with the review: the review's 65/64 against 81/64 and its kernel-checked per-site and per-edge lift lemmas agree with the author. Its sufficient condition ("minimizing branch and `usesBest`") is correct, but `usesBest` is superfluous for the lift identity, as the author states. Under `usesMin` everywhere the connector does not depend on the tags, so the bond tags of each edge sum out alone whatever the predictor branch. The review's further statement about inert tags concerns the conditional output law, not the identity.
10. The R68 note still says "Checker: pending" (Labels, E9.6). The author or the executor should replace it by a reference to this note when the branches are gathered; the checker did not edit the author's text.

## Not done / not checked

- No different-family review; the label **verified** is therefore not claimed.
- The Birkhoff statements (B1), (B2) were not opened in a source (no network). Their numerical tests are floating point.
- The general proposition E9.2 (coupling graph), the rectangular time cover and the bounds E9.4 were checked on paper and on finite models only, not in Lean.
- The checker did not formalize the factorized density as a tag-model partition function beyond the author's `density_factor`, nor a finite graph-covering lemma.
- The GAP of E9.5 (probability of winding fallback clusters) and its conjectured joint bound $|\Lambda_{\rm slice}|(Cp_k)^{t_k/(2J+7)}$ were read, not assessed quantitatively.
- The replay of the November closure itself was taken as verified, per the executor rules; the checker did not recompile it.

## Questions for the strategist

1. Should E9.2 be stated with its exact scope (sufficient; necessary for a single two-tag cycle; not necessary in general), and should the $k$-free bound replace the $(k-1)r<1$ form of E9.4(ii)?
2. Is a different-family check of E9 wanted before the R68 branch is gathered, or is the kernel-checked minimizing case with two same-family checks sufficient for its use in E8(a)?
