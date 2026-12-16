# YM-R428d. End-to-end audit of the YM-R428c D Wilson purity certificate

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 15, 2026. This is request R-106 of the Codex principal investigator (tracker 654). The reviewer had no earlier involvement with YM-R428c: it wrote neither reader and did neither of the two earlier scoped reviews.

**Audited:** `notes/YM-R428c-wilson-conditional.md` at commit `eda04466` (SHA-256 prefix `f1cfdb5c2cbae215`), with the applicable YM-R129 and YM-R131 derivations. The author's branch was not touched.

## Verdict

**Accept**, for the finite statement as written. On the isotropic periodic SU(2) Wilson boxes $B=(2,4,4,4)$ and $D_{\rm box}=(4,4,4,4)$, the sufficient bound D1 gives

- $\kappa=2\log Z(B)-\log Z(D_{\rm box})<\frac1{80}$ for $0\le\beta\le0.523$;
- $\kappa<\frac1{45}$ for $0\le\beta\le0.545$.

The bound covers every spin and all eight electric fluxes. It is a strong-coupling statement on one box. It implies nothing uniform in the cutoff, and nothing at the couplings of the returning family.

- Each of the six proof obligations was reconstructed independently; findings 1–6 below.
- No step fails.
- Two exact controls and a negative control test the combinatorial core (finding 3).
- An independent implementation, written from the note alone, reproduces all eight endpoint values and the four grid endpoints (finding 6).

The changes requested are clarifications only.

## Findings, one per obligation

**1. Hilbert space, normalization, projection, min–max, trace pair: correct.**

- $A=\sqrt D\,(W/\!\int W)\sqrt D$ has the nonzero spectrum of the Wilson transfer $hDh$, since $h^2=W$; the common factor cancels in the purity.
- The empty electric vector satisfies $De=e$, so $\langle e,Ae\rangle=\int W/\!\int W=1$ and $\lambda_0\ge1$.
- Compressing away one vector interlaces: $\lambda_{j+1}(A)\le\lambda_j(QAQ)$. Hence $S_2=\sum_{j>0}(\lambda_j/\lambda_0)^2\le\sum_{j\ge1}\lambda_j(A)^2\le\|QAQ\|_{\rm HS}^2$, and $\kappa=2\log(1+S_2)-\log(1+S_4)\le2\|QAQ\|_{\rm HS}^2$.
- Period 2 gives $\operatorname{Tr}A^2$ and period 4 gives $\operatorname{Tr}A^4$, the trace pair in the right order. No commutation of $Q$ with $W$ is used.

**2. The coefficientwise majorant (2)–(3): correct.**

- *(2).* It is the diagonal of the label-and-gauge projector: $\prod_e(k_e+1)a_{k_e}\int\prod_e\chi_{k_e}(U_e^{-1}g_vU_eg_w^{-1})\,dg$, using $\chi(x^{-1})=\chi(x)$.
- *The vertex Haar formula.* $\mathbb E[g^{\otimes2m}]=\sum_\pi|\epsilon_\pi\rangle\langle\epsilon_\pi|/(m+1)!$ is exact for SU(2), even though the matchings are linearly dependent. I rederived it from $\int e^{\operatorname{Tr}Yg}dg=\sum_m\det Y^m/(m!(m+1)!)$ and Cauchy–Binet. As a check, at $m=2$ the trace is $3\cdot4/6=2$, the dimension of the invariant space.
- *Same-bond cancellation.* A matching that pairs two strands of the same bond at one end vanishes: the transposition is absorbed by the symmetrizer and negates the alternating factor.
- *The remaining steps.* Jensen on the permutation average, and $|\operatorname{tr}|\le2$ per strand component, give $4^{c}$. The surviving matchings have $k_e\le m_v$, so the factorial domination $\prod_e(k_e+1)!\le\prod_v(m_v+1)!$ holds.
- *Bessel ratios.* $R_i=I_{i+1}/I_i$ decreases in $i$, so $a_i\le a_1^i$. The recurrence gives $R_3\le b/8$, $R_2\ge b/(6+b^2/8)$, $R_1\le h(b)$, and $a_1$ is increasing in $b$.
- *Domains.* For $s=t\le\frac34$: $x=h(0.75)=0.186<\frac15$ and $r=h(3)=0.57\le1$.
- *Exact controls.* A single plaquette loop with spin $\frac12$ has $\|V\|^2=a_1^4|\operatorname{Tr}U_P|^2\le4x^4=M$, with equality at $U_P=1$. A lone spin-one bond has no invariant state, and $\mathcal P(k)=\emptyset$, so both sides vanish.

**3. The traversal count (4): correct, with a brute-force check.**

- *The count.* For labelled occurrences, the number of (pairing, root, direction) triples equals the sum over closed non-backtracking walks of $\prod_ek_e!$. Each labelled walk determines the triple uniquely, so the factor $2n$ and the cancellation of the edge factorials hold whatever the period of the word.
- *Non-backtracking.* The closing step enters through the trace, and $B$ enforces the same-end exclusion at the root as well.
- *The signed determinant.* $\det(I-xB_w)=(1-x^2)^{E-V}\det(I-xA_w+5x^2I)$ is the Ihara–Bass identity for the 6-regular torus with $\mathbb Z_2$ voltages. It holds for the multigraph at side two, and it is positive for $5x<1$.
- *Control.* I enumerated the theta graph (two vertices, three parallel bonds) by brute force, over every label and every pair of vertex matchings with weight $4^c$. It reproduces $[x^n]\det(I-xB)^{-2}=0,12,0,90,0,548,0,2979$ for $n=1..8$.
- *Negative control.* Allowing same-bond pairings gives $18,243,2916$ at $n=2,4,6$, so the test discriminates.

**4. Conditional integration (5): correct.**

- Links in $I$ share no plaquette, so given the rest they are independent under $W$.
- Each conditional law is $\propto e^{bX(UR^{-1})}$ with $b\le4s$, and by Schur $\mathbb E[\rho_i(U)]=a_i(b)\rho_i(R)$.
- Each spin network is linear in the matrix of every link it occupies. At a chosen link exactly one of the two labels is nonzero, so the conditional expectation replaces that matrix with a scalar of at most $a_1(b)\le h(4s)=r$. This holds for either parity of the label.
- The expectation is taken inside the block before the Hilbert–Schmidt norm is formed. The pointwise bound (3) at the shifted configuration then gives $\|A_{kl}\|_{\rm HS}^2\le M_kM_lr^{2q}$.
- The center flip on a seam fixes $W$ and the Haar measure, so blocks of different flux vanish.

**5. Family bounds (6) and the low space (7): correct.**

- *No edge transitivity inside a sector.* The anchor probabilities are computed on the full family, which is invariant under lattice automorphisms (axis permutations included), and only afterwards restricted to equal flux. Within one flux sector no edge transitivity is needed.
- *The anchor caps.* $P(a_k\in S_l)\le H_Y/(EF_Y)$, since support size is at most degree, and the plaquette-neighbor cap is 12.
- *Monotone substitution.* The coefficients $r^4$, $r^2-r^4$ and $1-r^2$ are nonnegative, so replacing the bad and equal masses by their caps keeps an upper bound, with $J_0\le B_0\le T$.
- *Ordered pairs.* The ordered low–high sum carries the factor 2.
- *Low cycles.* $|\chi_{1/2}|^2=1+\chi_1$, and $a_2(b)\le r\cdot4s/6$ by $R_2\le b/6$, which gives (7).
- *The side-four table, recounted.* The 192 plaquettes have flux zero and $m=1$, giving $192\cdot191=36{,}672$ distinct pairs with $q=2$. I checked the touching cases: for squares sharing an edge, in the same plane or across planes, the opposite edges are parallel at distance two or diagonal, and never lie in one plaquette. The 48 straight winding lines have $m=4$: per direction there are 64 ordered adjacent pairs, whose maximal non-touching set in the symmetric difference has size 4, and 176 others with $q=8$. That gives 192 and 528 over the three directions, as in the table.

**6. Endpoints and monotonicity: correct.** The sufficient expression is nondecreasing in β: the masses have positive coefficients, $h$ is increasing, the minima are monotone, and $U$ is increasing in its arguments. So the binary search over β is valid. This is monotonicity of the bound, not of the true cost.

The program [`Rust/exact-transfer/examples/ym_r428d_endpoint_replay.rs`](../../../../Rust/exact-transfer/examples/ym_r428d_endpoint_replay.rs) was written from the note alone, without either Python reader. It evaluates D0 and D1 in binary64, using twisted Fourier momenta for the eight flux masses ([output](../ledger/evidence/YM-R428d/replay.txt)).

| Bound | Last pass: replay vs note | Next point: replay vs note |
|---|---|---|
| D0, $\frac1{80}$ | $0.491$: $0.0122697149521$, rel. diff. $9\times10^{-14}$ | $0.492$: $0.0125722860540$ |
| D0, $\frac1{45}$ | $0.515$: $0.0219900203380$, $5\times10^{-14}$ | $0.516$: $0.0225307144275$ |
| D1, $\frac1{80}$ | $0.523$: $0.0123821634566$, $2\times10^{-13}$ | $0.524$: $0.0127096828920$ |
| D1, $\frac1{45}$ | $0.545$: $0.0219566617236$, $9\times10^{-14}$ | $0.546$: $0.0225350478719$ |

- The grid scan returns the last passes 0.491, 0.515, 0.523 and 0.545.
- At $\beta=0.5$, D1 is $0.0067671$, which is twice the note's three terms: $2(0.00116005+0.00161901+0.00060448)$.
- These agreements validate the arithmetic and my reading of (6)–(8). The correctness of the bound rests on findings 1–5.

## Requested clarifications (not blocking)

1. In the statement, say that the short direction is time and that axis permutation transfers the bound to the other three seed boxes. The note implies this but does not state it.
2. Note in §5 that every $q$ in the table is a lower bound on the available independent set. A larger $q$ only helps.
3. Record that the evidence readers are Python. Ernest's language order prefers Rust for new readers; the present Rust replay can serve as a third implementation if wanted.

## Labels

| Statement | Label |
|---|---|
| Findings 1–5 | **reproduced** by an independent derivation by a second family |
| The theta-graph and negative controls; the endpoint replay | **reproduced** (exact enumeration; independent binary64 implementation) |
| The finite-box result | strong-coupling, one box; **no** cutoff-uniform or physical-length conclusion |
