# YM-SUSY5r. Cross-family review of the pure stress-tensor route

Reviewed on master: YM-SUSY2 (e29f61d1e), YM-SUSY3 (1fc063d4e),
YM-SUSY4 (51a9345e7), YM-SUSY5 (4211138ae) and the November source audit
YM-SUSY2r-november-ward (bacf6a1b6). The texts on master differ from the
submitted ones only in re-cited commit hashes. Reviewer: Claude Opus 5.5,
a different model family from the author. The same-family reviews
YM-SUSY2r (c07914a22) and YM-SUSY3r (b3f46ff9c) were read together with the
packets, so this review is not blind to them. Paper review with exact
checks; no measurement, no Lean run, no device.

## Result

1. **Verdicts.** SUSY2 **ACCEPT WITH CHANGES** (C1, C2). SUSY3 **ACCEPT**. SUSY4 **ACCEPT**. SUSY5 **ACCEPT WITH CHANGES** (C3–C5). November audit **ACCEPT** (addition C6). No mathematical error was found. None of the packets claims a gap, and none follows from them.
2. **Ward charge.** On every issued phase the November source states the operator identity \(i[Q,\Phi(m)]=\Phi(-t\cdot\partial m)\) for its own constructed stress field, as an equality of endomorphisms of the cyclic word domain, for \(m\) of compact support. It states no estimate on energy-compressed fields. No packet uses a stress tensor or Ward identity beyond this.
3. **Domain.** SUSY5 uses graph density only after its Schur estimate has supplied continuity, which is correct. The promotion to the smooth domain can be avoided: a bound on the single field \(D\) between low-energy vectors and arbitrary energies suffices, with no bound on the other cyclic fields (Proposition 1).
4. **Relation to the gap.** Given that bound (P1), the soft-transfer estimate (N2) and all-state smallness (N1′) are together equivalent to the gap. (N2) is implied by the gap and holds in gapless free theories, so it is strictly weaker. All of the infrared content is in (N1′).
5. **Vacuum criterion.** \(\rho_2((0,u])=o(u)\) is implied by the gap. It implies all-state smallness under one further condition (S) on local spectral projections (Proposition 2). Xu derives the corresponding estimate from supersymmetry; for the pure theory it is open.
6. **Comparators.** Free scalar, free Maxwell and any product with free Maxwell satisfy every hypothesis except (N1′) and the vacuum criterion. The product shows that the Wightman axioms and the stress Ward laws cannot imply either one.
7. No supersymmetric input enters the pure-theory packets.

## Labels

- Item 2: **source-claims**, read at `LEAN2@c1bb5a55`; not kernel-checked here.
- Items 3–5, including Propositions 1–3: **conjectured** (paper derivations below, awaiting review).
- Item 6: the free pair densities are **reproduced** (Part B of the checker); the comparator argument is **conjectured**.
- The spin-two weight, the iteration exponents, the block weights and the measure reformulation: **reproduced** (Parts A, C, D, E).
- Item 7: a reading of the packets, with the table in Evidence §6.

## Evidence

### 1. What the November source grants

Paths are relative to `LEAN2@c1bb5a55:lean/`.

| Fact | Location |
| --- | --- |
| The stress is a grade-four field of the constructed hierarchy, `stress := F.sector.energy` | `YangMills/CorrelationHierarchy.lean:48`; `YangMills/WilsonProof/Hierarchy.lean:13–29`; `YM/Spec/Closed.lean:33–36` |
| Its Minkowski form \(-\zeta_a\zeta_bT^{\rm E}_{ab}\) | `YangMills/VacuumReconstruction.lean:35–40` |
| Symmetry, Lorentz covariance and conservation as operator identities | same file, 54–64 |
| Charge identity `implements` | same file, 65–87 |
| Translations act trivially on labels; Hermiticity of the stress | same file, 96–97 and 102–103 |
| Domain: the span of all smeared words on the vacuum, invariant, tempered | `YangMills/Wightman.lean:62–91` |
| One theory and one such law for every character | `YangMills/VacuumReconstruction.lean:139–142` |
| The phases are part of the public limit | `YangMills/Existence.lean:27–31`; `Comparators/Existence/Solution.lean:57–70` |
| Proof of the charge identity | `YM/EveryPhase/Charge.lean:104–177`; `YM/EveryPhase/Implement.lean:94–116`; `YangMills/WilsonProof/PhaseAwards.lean:27–70` |

For a constant Lorentz path the derivative label vanishes by injectivity
of `toLabel` (`CorrelationHierarchy.lean:120`), and every label has a
graded representative (line 122). Hence, with \(t\) the translation vector,
\(\int f=1\), \(f\) real, and \(c=1\) on a ball whose exterior is spacelike to
\(X\supseteq\operatorname{supp}m\) during \(\operatorname{supp}f\),
\[
 Q=\sum_bT_{0b}(t_b\,c f),\qquad i[Q,\Phi(m)]=\Phi(-t\cdot\partial m)
 \quad\text{on }\mathcal D .
\]
The signs agree with \(U(x)\) and the pullback convention
(`Wightman.lean:200–201`, 229–231), where \(T_{0b}\) carries lower indices.
Only \(m\) must have compact support; the vectors in \(\mathcal D\) are
arbitrary Schwartz words.

The passage from \(L_R=-\int\chi(x/R)\,C\cdot D\) to this product cutoff is
correct. On \(|x^0|\le R\), \(|\mathbf x|<\tfrac32R\) the Euclidean radius is
below \(2R\), and the rest is spacelike to a test in \(|x^0|,|\mathbf x|\le M\)
once \(R>4M\). Conservation is applied to the test \(\chi\,\Delta w\), and
locality is the source's W3 (`Wightman.lean:107–114`). So
\(i[L_R(a),A]=a^\mu\partial_\mu A\) holds on \(\mathcal D\) for words \(A\) with
compact tests. This answers hypothesis (T2) of YM-SUSY1r.

Not granted by the public statement: any bound on \(P_ED_IP_E\), any
estimate at small energy transfer, any affiliation of the fields with
bounded local algebras. `sliceGrowth` (lines 119–124) bounds vacuum
functions for fixed labels.

The internal record contains one infrared estimate that the audit does
not mention. `Completed.light` and `Completed.heat`
(`YM/EveryPhase/Extension.lean:50–56`; proof
`YM/EveryPhase/Light.lean:221–232`) state, for each word \(A\) with compact
tests and uniformly over all phases,
\[
 \|\mathbf 1_{(0,u]}(H)A\Omega\|^2\le M_Au^2,\qquad 0<u\le1 .
\]
The free massless scalar saturates it. It concerns vacuum vectors at a
fixed smearing scale and does not help here (Evidence §4).

### 2. The bootstrap without the smooth domain

Let \(\mathcal D\) be the word domain of one phase and \(D_I\) the projected
stress curl. For \(\psi,\varphi\in\mathcal D\), not both multiples of
\(\Omega\), the function \(x\mapsto\langle\psi,D_I(x)\varphi\rangle\) is smooth
and polynomially bounded, because a translation-invariant tempered
distribution is smeared in all variables but one. So
\(\langle\psi,D_I(0)\varphi\rangle\) is determined by the word functions, and
so are its values on filtered vectors \(\chi(H)\varphi\),
\(\chi\in C_c^\infty\), by integrating over the external times. The band
forms of SUSY5 are therefore automatically compatible. Only a bound is
assumed:

- **(P1)** There are \(e_*>0\), \(C\) and \(m\) such that \(|\langle\psi,D_I(0)\varphi\rangle|\le CE^m\|\psi\|\|\varphi\|\) for \(E\ge1\) and filtered words \(\psi,\varphi\) of energy at most \(E\) and \(e_*\).
- **(N2)** For some \(\alpha>1\), \(\|P_E(D_I)_{\le\tau}P_E\|\le CE^{5-\alpha}\tau^\alpha\), \(0<\tau\le E\le e_*\).
- **(N1′)** \(\liminf_{E\downarrow0}B(E)/E^5=0\), \(B(E)=\max_I\|P_ED_I(0)P_E\|\).

For \(\varphi=\Omega\), (P1) follows from temperedness. The assumption is
uniformity over unit vectors of energy at most \(e_*\).

**Proposition 1.** In a phase with the source laws of Evidence §1, (P1),
(N2) and (N1′) imply \(\mathbf 1_{[0,d)}(H)\mathcal H=\mathbb C\Omega\) for some
\(d>0\).

*Proof.* (a) *Filtered words.* Let \(\varphi\in\mathcal D\),
\(\psi=\chi(H)\varphi=\int\check\chi(s)U(s)\varphi\,ds\), and let \(A\) be a
polynomial in smeared fields with formal adjoint \(A^\dagger\). Words are
jointly continuous in their tests (`surface` and `tensor`,
`VacuumReconstruction.lean:108–109, 134–136`), and Schwartz seminorms of
translated tests grow polynomially, so
\(\|A^\dagger U(s)\varphi\|\le C(1+|s|)^M\). For
\(\eta\in\mathcal D\),
\[
 \langle\psi,A\eta\rangle
 =\Bigl\langle\int\check\chi(s)A^\dagger U(s)\varphi\,ds,\ \eta\Bigr\rangle .
\]
Thus \(\psi\in\operatorname{Dom}((A|_{\mathcal D})^*)\) for **every** \(A\),
with no energy bound on the fields in \(A\). Filtered words with
\(\operatorname{supp}\chi\subset(-\infty,E)\) are dense in
\(\mathbf 1_{[0,E)}(H)\mathcal H\).

(b) *Commutator.* On \(U(s)\varphi\), \(U(s')\varphi'\) the identity
\(i[L_R,D(f)]=(a\cdot\partial D)(f)\) is exact. Integration over \(s,s'\) gives
it between filtered words, as
\(\langle L_R^\dagger\psi,D(f)\psi'\rangle-\langle D(f)^\dagger\psi,L_R\psi'\rangle\).
For external energies at most \(e_*\) the blocks
\(\|P_{I_\ell}L_RP_e\|\) and \(\|P_{I_\ell}D(f)P_e\|\) are bounded by (P1), the
first with rapidly decreasing transfer tails. The intermediate sum
converges and the identity extends to \(P_e\mathcal H\). Every block in the
SUSY2 iteration has one side of energy at most \(e\), so (P1) is all that
is used. (N2) at \(\tau=E'\), compressed as in SUSY4, gives \(B(E)\le CE^5\)
at small \(E\).

(c) *Iteration.* As in SUSY2 and SUSY4. With
\(b_{n+1}\le CL^{4p}2^{8pn}b_n^{2p}+C_NL^{(4-N)p}2^{(8-N)pn}\) and
\(p=\alpha/(1+\alpha)\), the target \(aL^{-\kappa}2^{-\lambda n}\) closes for
\(\kappa\ge4\alpha/(\alpha-1)\), \(\lambda>8\alpha/(\alpha-1)\). The constants
\(a\), then \(L\), are chosen before \(e\), so one small \(e\) with
\(b_0\le aL^{-\kappa}\) suffices. Hence \(P_{e/2}D_IP_{e/2}=0\).

(d) *Conclusion.* For \(d<e/2\), \(\|L_R^\dagger P_d\|+\|L_R\Omega\|\to0\). For a
filtered word \(\psi\) of energy below \(d\) and any compact word \(A\),
\(|\langle\psi,HA\Omega\rangle|\le\|L_R^\dagger\psi\|\|A\Omega\|+\|A^*\psi\|\|L_R\Omega\|\to0\),
where \(\|A^*\psi\|<\infty\) by (a). So \(H\psi=0\), and uniqueness of the
vacuum finishes the proof. ∎

Step (a) removes the condition in SUSY5 section 3 that the cyclic fields
of the Ward identity satisfy band bounds. Lorentz covariance turns \(d\)
into a gap in invariant mass.

**On density and continuity.** An operator can preserve a core of every
\((1+H)^l\) without extending to \(\mathcal D_\infty\). Take
\(H=x\) on \(L^2([0,\infty))\), the domain of smooth compactly supported
functions, and multiplication by \(e^x\). SUSY5 does not make this
error. Its density steps come after the graph-norm bound, and its last
paragraph states the limitation.

### 3. The vacuum criterion and all-state smallness

Let \(V(E)=\sum_I\|P_ED_I(0)\Omega\|^2\). SUSY3 and SUSY4 show, correctly, that

- **(V)** \(V(E)=o(E^{10})\) \(\iff\) \(\rho_2((0,u])=o(u)\).

The converse direction to all states needs a uniform statement on small
regions:

- **(S)** There is \(\sigma(\eta)\to0\) as \(\eta\to0\) such that, for every fixed \(f\in C_c^\infty(B_\eta)\) and \(f_E(x)=f(Ex)\), \(\limsup_{E\downarrow0}\sup_L\|P_E(L-\langle\Omega,L\Omega\rangle)P_E\|\le\sigma(\eta)\), where \(L\) runs over the spectral projections of \(|D_I(f_E)^*|\) onto bounded intervals.

**Proposition 2.** (P1), \(B(E)=O(E^5)\), (V) and (S) imply
\(B(E)=o(E^5)\). It suffices that \(V(KE_j)=o(E_j^{10})\) for every \(K\) along
one sequence \(E_j\to0\); then \(B(E_j)=o(E_j^5)\).

*Proof.* This is the argument of Xu, arXiv:2612.20720v2, subsection D.3,
checked step by step without its supersymmetric estimate (D.4). In units \(H/E\) put
\(X_E=E^{-5}D_I\). Choose \(g\) with \(\widehat g=1\) on the transfers of
\(P_1\). These lie in \(\overline V_+-2e_0\). A distribution that vanishes on
\(B_\eta\) and has spectrum in this translated cone is zero, so \(g\) is
approximated by some \(f\in C_c^\infty(B_\eta)\), independent of \(E\), with
\(\|(X_E(g)-X_E(f))P_1\|<\epsilon\). By (V) and the tails from (P1),
\(\|X_E(f)^*\Omega\|\to0\). Let \(A=X\mathbf 1(|X|\le\Lambda)\) for the closure
\(X\) of \(X_E(f)\), with \(\Lambda\) large, and
\(L=\mathbf 1_{(\lambda,\infty)}(AA^*)=\mathbf 1_{(\sqrt\lambda,\Lambda]}(|X^*|)\).
Then
\[
 \langle\Omega,L\Omega\rangle\le\lambda^{-1}\|A^*\Omega\|^2\to0,\qquad
 \|P_1L\|^2\le\sigma(\eta)+o(1),\qquad \|(1-L)A\|\le\sqrt\lambda ,
\]
and \(\limsup\|P_1X_EP_1\|\le\epsilon+C\sqrt{\sigma(\eta)}+\sqrt\lambda\) with
\(C\) independent of \(\eta\). ∎

Closability holds because the stress is Hermitian. No bounded local
algebra is needed in this formulation. Consequently, given (P1), (N2)
and (S), the gap is equivalent to the vacuum statement (V).

**Proposition 3 (phases).** Let
\(C_D(t)=\sum_I\langle D_I\Omega,e^{-tH}D_I\Omega\rangle\) be read in the
unselected limit, the one to which the Wilson correlations converge
(`Existence.lean:23–26`). If \(t^{10}C_D(t)\to0\), then along one sequence
\(E_j\to0\) almost every phase satisfies \(V(KE_j)=o(E_j^{10})\) for all \(K\).

*Proof.* The separated correlations are the phase average
(`CorrelationHierarchy.lean:133–134`), and \(D_I\) has zero mean in every
phase because it is a derivative, so no phase-dependent subtraction
occurs. Each phase return is nonnegative and \(V_i(E)\le e\,C_{D,i}(1/E)\).
The phase averages of \(V_i(KE)/E^{10}\) therefore vanish as \(E\to0\) for
each integer \(K\); pass to a diagonal subsequence. ∎

### 4. Remaining hypotheses and their relation to the gap

| Hypothesis | In the source | Free massless fields | Relation to the gap |
| --- | --- | --- | --- |
| Conserved stress with operator charge | stated | hold | neutral |
| (P1) one-sided polynomial bound on \(D\) | no | hold | neutral; an ultraviolet and domain bound |
| (N2) soft transfer, \(\alpha>1\) | no | hold with \(\alpha=4\) | implied by the gap; strictly weaker |
| (N1′) all-state smallness | no | **fails** | implied by the gap; equivalent to it given (P1), (N2) |
| (V) \(\rho_2((0,u])=o(u)\) | no | **fails** | implied by the gap; equivalent to it given (P1), (N2), (S) |
| (S) small-region uniformity | no | expected, not checked | implied by the gap |

If a gap \(m\) exists, \(P_E\) is the vacuum projection for \(E<m\) and
\(\langle\Omega,D\Omega\rangle=0\), so (N2), (N1′), (V) and (S) hold trivially at
small \(E\).

The vacuum measure shows how far apart the statements are.

- Existence of \(T\) alone gives \(\rho_2((0,u])=o(1)\). The summed weight of \(T\) is \(\tfrac73s^2+2sK+\tfrac23K^2\ge\tfrac23\omega^4\) (check A5), so \(\rho_2\) is finite near zero. This is stronger than what `Completed.light` yields.
- (N2) gives \(\rho_2((0,u])=O(u)\), since \(V(E)\le CB(E)^2\). It is a genuine infrared condition, not a technical one.
- (V) is \(o(u)\), and \(B(E)=o(E^5)\) implies it; a gap gives \(0\) for small \(u\).

Not known to the reviewer: whether (N1′) alone, with the genuine charge
and without (N2), implies a gap; and whether (V) alone does. No gapless
example with a genuine charge satisfying either was found.

### 5. Comparators

| Theory | Charge | (P1), (N2) | (V) | (N1′) | First failure |
| --- | --- | --- | --- | --- | --- |
| Free massless scalar | yes | yes | no | no | \(\rho_2=c\,ds\), \(c>0\) |
| Free Maxwell | yes | yes | no | no | same, twelve times larger |
| \(X\otimes\)Maxwell, \(X\) any theory with the other hypotheses | yes | yes | no | no | the Maxwell factor |
| Generalized free spin-two tensor, \(d\rho_2=ds\) | **no** | yes | no | no | charge and smallness |
| Generalized free spin-two tensor, \(d\rho_2=s\,ds\) | **no** | yes | yes | yes | the charge only |

- *Scalar and Maxwell.* A back-to-back pair at rest has \(T_{00}=T_{0i}=0\). The angular average of its traceless part is \(\tfrac8{15}\omega^4\) times the spin-two projector for the scalar and \(\tfrac{32}5\omega^4\), summed over polarizations, for Maxwell (B1, B2). Since \(\omega^4=s^2/16\) and massless two-body phase space is constant, \(\rho_2\) has constant positive density. Dilations give \(B(E)=E^5B(1)\) with \(B(1)>0\).
- *Soft bound for the scalar.* The estimate \(\asymp E\tau^4\) of YM-SUSY2r was rederived. The upper bound uses \(|K|\le C\tau\sqrt{\omega_p\omega_q}\) with the transfer or pair region of volume \(O(\tau^3)\) or \(O(\tau^6)\). The lower bound uses \(D_{200}+D_{211}\), in which the traces cancel. For Maxwell the bound is that of YM-SUSY1r and was not redone.
- *Product.* The total stress is the sum and its charge generates the total translations. \(P_E\le P_E\otimes P_E\) transfers (P1) and (N2) from the factors. The vectors \(D^X\Omega\otimes\Omega\) and \(\Omega\otimes D^{\rm M}\Omega\) are orthogonal, so \(B(E)\ge\|P_ED^{\rm M}\Omega\|\ge cE^5\). With \(X\) an issued phase this satisfies W0–W3 and the laws of `ContinuedStress`. A proof of (N1′) or (V) must therefore use information about the theory that these statements do not contain.
- *Generalized free tensors.* A field linear in creation and annihilation operators has scalar commutators, so no smear of it implements translations. With \(d\rho_2=s\,ds\) one has \(V(E)=cE^{12}\) and \(\|P_ED_{\le\tau}P_E\|\le C\sqrt E\,\tau^{11/2}\). With \(d\rho_2=ds\) the last bound is \(C\sqrt E\,\tau^{9/2}\le CE^{7/2}\tau^{3/2}\). The first case confirms that the charge hypothesis cannot be dropped.
- *An infinite tower of free fields with masses tending to zero* fails earlier. Its spin-two measure is infinite on every \((0,u]\), so the total stress does not exist.

SUSY5 taken alone is not contradicted by any comparator: free fields
satisfy its bounds and its conclusion, and it asserts nothing infrared.

### 6. Supersymmetric input

| Where Xu uses supersymmetry | Pure-theory packets |
| --- | --- |
| The term \(c\,\partial F\), \(F=*dJ\), in (7.1) | absent; \(D=\Pi\partial T\) |
| The shell estimate (6.5), hence (7.4) | assumed as (N2) with general \(\alpha>1\) |
| \(B(E)=O(E^5)\) in (D.3) | derived from (N2) in SUSY4 |
| Strict timelike vacuum estimate C.2 | stated as the open criterion (V) |
| Small-ball estimate (D.4) for the lift D.3 | not used; all-state smallness is assumed |

The values \(\alpha=3/2\), \(\kappa=12\), \(\lambda=25\) appear in SUSY2 only as a
consistency check.

### 7. Claims checked

| Claim | Status |
| --- | --- |
| SUSY2 §1: support, trace, cyclic sum, divergence, \(C=0\) in the future, \(L_R\) as charge plus spacelike terms | rederived |
| SUSY2 §2: \(b\le Cg^p\), \(2p>1\iff\alpha>1\), tail and dyadic sums, order of constants | rederived; exponents verified (C1–C4) |
| SUSY2 §3: scalar obstruction; \(\alpha=1\) gives no gain | rederived; B1, C4 |
| SUSY3 §1: scalar part and improvement terms drop out; null cone | rederived; A2, A4; null-rotation algebra as in YM-SUSY1r |
| SUSY3 §2: weight \(W\) and two-sided bound on \(V\) | verified (A1, A3) and rederived |
| SUSY3 §3: \(V\) against \(C_D(t)\) | rederived |
| SUSY4: liminf entry, lower bound \(cE^5\) in gapless theories, \(M(u)=o(u^2)\iff\rho_2((0,u])=o(u)\) | rederived; E1, E2 |
| SUSY5 §2: transfer localization, Schur weights, identification on \(\mathcal D\) | rederived; D1, D2 |
| SUSY5 §3: extension to \(\mathcal D_\infty\) | rederived; not needed after Proposition 1 |
| November audit: statements, line references, core property of compact words | checked against the source; core argument rederived |
| Karateev's normalization of \(\rho_2\) | not checked; every statement used is invariant under a positive constant |

### 8. Requested changes

- **C1 (SUSY2 §2).** "A common dense local-product domain" does not justify inserting energy projections. Refer to SUSY4, or state (P1) and the filtered-word argument.
- **C2 (SUSY2 §2).** Note that \(B(E)=o(E^5)\) is superseded by the liminf condition of SUSY4.
- **C3 (SUSY5 §3).** Remove the requirement of band bounds on the cyclic fields; step (a) of Proposition 1 replaces it.
- **C4 (SUSY5 §1).** State that the band forms are the canonical point forms, so that compatibility is automatic and only the norm bound is assumed. The bound for the adjoint is automatic because \(D_I\) is Hermitian.
- **C5 (SUSY5 §1).** The two-sided bound for every needed field can be weakened to (P1).
- **C6 (November audit).** Record `Completed.light` and `Completed.heat`, and why they do not reach (V).

None of these changes a stated conclusion.

### 9. Commands

From the worktree root:

    rustc --edition 2021 -O -C overflow-checks=on -C codegen-units=1 \
      -o <build-dir>/susy5r_checks \
      docs/plans/yang-mills-mass-gap/ledger/evidence/YM-SUSY5r/susy5r_checks.rs
    nice -n 19 taskset -c 0 <build-dir>/susy5r_checks \
      > docs/plans/yang-mills-mass-gap/ledger/evidence/YM-SUSY5r/susy5r_checks.txt

Seventeen checks hold, four of them negative controls (A6, B3, C4, D2),
in 0.05 s with 2.2 MB. The statements were registered in
`ledger/evidence/YM-SUSY5r/REGISTRATION.md` before compilation. The first
run aborted because one sample momentum was null by the reviewer's
mistake; the registration records the replacement.

## Not done / not checked

- No Lean run and no axiom audit of the November theorem. The proofs behind `implements` and `Completed.light` were read at the level of statements and the final assembly, not line by line.
- (P1), (N2), (N1′), (V) and (S) are not proved or disproved for any phase of the November theory.
- (S) was not proved for the free massless theories. By dilation covariance it reduces there to a compactness property of local operators at fixed energy, known in the literature (from memory, unverified).
- The soft bound for Maxwell was taken from YM-SUSY1r.
- Existing literature on stress-tensor bootstraps was not searched.
- Propositions 1–3 are the reviewer's own and need independent review.

## Questions for the strategist

1. Should the route be restated as "(P1), (N2) and (S) reduce the gap to the vacuum two-point criterion (V)"? This is sharper than all-state smallness and separates one dynamical statement from three uniformity conditions.
2. Is there any mechanism for (N2) or (S) in the pure theory? Without one, the route remains a reformulation.

## Resume here

Done: verdicts, source reading, comparators, exact checks and
Propositions 1–3. Next: an independent review of Propositions 1 and 2. If
they stand, attempt (S) for the free massless scalar as a calibration,
then look for a source of (N2) that is not supersymmetric. A numerical
test of (V) is not recommended before that, because a finite range of \(t\)
cannot separate \(o(t^{-10})\) from \(t^{-10}\).
