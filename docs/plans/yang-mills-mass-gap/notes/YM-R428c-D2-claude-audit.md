# YM-R428c D2 review. Centered plaquettes and overlap moments

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 15, 2026. This is request R-110 of the Codex principal investigator (tracker 654). The reviewer wrote neither arithmetic reader; one of those was written by Claude Sonnet 5.5, a different model in the same family.

**Audited:** `notes/YM-R428c-wilson-centered.md` at `acd9523c` (SHA-256 prefix `4d16547995188306`), with `ledger/evidence/YM-R428c/centered`.

**Dependency.** The review is explicitly conditional on D at `eda04466`: the physical transfer identification and the labelwise majorant with conditional integration, D (1)–(5) and (7). D was accepted in R-106 ([`YM-R428d-claude-wilson-audit.md`](YM-R428d-claude-wilson-audit.md), branch `ym/YM-R428d-claude-wilson-audit`), so the condition is met, subject to that review.

## Verdict

**Accept, conditional on D**, for the finite statement as written. On the isotropic periodic SU(2) Wilson boxes $(2,4,4,4)$ and $(4,4,4,4)$:

- $\kappa<\frac1{80}$ for $0\le\beta\le0.642$;
- $\kappa<\frac1{45}$ for $0\le\beta\le0.659$.

The bound covers all spins and all eight fluxes. It is a strong-coupling statement about one box. It gives no cutoff-uniform or physical-length conclusion.

- Each step of the brief was reconstructed by hand.
- Three exact controls, each with a negative variant where applicable, test the coloring, the short-distance geometry and the marked-moment identities.
- An independent binary64 replay, written from the note alone, reproduces all six printed values to about $10^{-11}$ relative, the term breakdown at 0.600, and both grid endpoints.

No step fails. The requested changes are clarifications only.

## Findings

**1. Rank-one decomposition and centering: correct.**

- *The decomposition.* In the basis (empty, nonempty), $A=\int\binom{1}{V}\binom{1}{V}^*d\mu=|Ae\rangle\langle Ae|+0\oplus S$, with $S=\int(V-m)(V-m)^*d\mu\ge0$.
- *Shift independence.* For any fixed $a$, $\int(V-a)(V-a)^*=S+(m-a)(m-a)^*\ge S$.
- *Interlacing.* Weyl's inequality for a rank-one positive perturbation gives $\lambda_{i+1}(A)\le\lambda_i(0\oplus S)$. Since $\lambda_0(A)\ge\langle e,Ae\rangle=1$, we get $\sum_{i>0}(\lambda_i/\lambda_0)^2\le\operatorname{Tr}S^2\le\operatorname{Tr}G^2$, the last step by ordered eigenvalue comparison of $0\le S\le G$. Then $\kappa\le2S_2\le2\operatorname{Tr}G^2$.
- *The neutral shift.* The shift sits only on the plaquette coordinates, which are neutral. The center flip on a seam negates every nonneutral feature and preserves $\mu$, so $G$ remains block diagonal in flux.
- *Winding labels.* Their true means vanish by the same flip, so shift zero there is already optimal.
- *The shift constant.* $m_*=2a_1(b)=\int\chi_1 f$ is the mean of one isolated face. $d_P=a_1(b)^4\le x^4$.

**2. The centered mean (2) and variance (3): correct.**

- *The deleted-plaquette law.* After the weight of P is deleted and every other bond is fixed, each free bond of P sees only its three other faces, whose remaining bonds are fixed. No other face contains two bonds of P. So the free bonds are independent tilted variables with radius at most $3b$, and their convolution has density $1+\sum_i d(i)\gamma_i\chi_i(UQ^{-1})$ with $0\le\gamma_i\le y^{ji}$.
- *The restored weight.* By $\chi_1\chi_i=\chi_{i-1}+\chi_{i+1}$, the coefficient of $\chi_i$ in $(\chi_1-m_*)f$ is $ia_{i-1}+(i+2)a_{i+1}-m_*(i+1)a_i$. Its constant term vanishes, and since $4x^2\le1$ its modulus is at most $ix^{i-1}+(i+2)x^{i+1}$.
- *The two series.* Orthogonality gives $\int\chi_i(U)\chi_i(U^{-1}Q)\,dU=\chi_i(Q)/d(i)$. With $z=xc$, the numerator is at most $\sum_{i\ge1}(i+1)c^i[ix^{i-1}+(i+2)x^{i+1}]=[2c+2x(1-(1-z)^3)]/(1-z)^3$, and the denominator is at least $1-\sum_{i\ge1}(i+1)^2z^i=2-(1+z)/(1-z)^3$. Their ratio is (2).
- *The variance.* By the tower property and $j=4$, $|\mathbb E\chi_1-m_*|\le\delta_4$. Then $-2m_*\mathbb E\chi_1+m_*^2\le2m_*\delta_4-m_*^2\le\delta_4^2$, and $\mathbb E\chi_1^2=1+\mathbb E\chi_2\le1+3a_2(4b)\le1+3u$ as in D (7).
- *An integrated bound only.* The bound $d_PV_*\le M_P$ holds because $V_*\le4$. Pointwise, the shifted plaquette feature can exceed $M_P$, and I checked that no step uses it pointwise: LL, the plaquette–high term and the remainder all use the integrated bound.
- *Shared edge and disjoint squares.* For a square sharing one bond, the three free bonds of P lie outside Q, so $\chi_1(U_Q)$ is fixed. For disjoint squares, all four bonds of P can be freed.
- *The counts, by brute force.* There are 192 squares, 4 per bond. Each square has 12 neighbors sharing exactly one bond, none share two or more, and 179 are disjoint. That gives 2304 and 34,368 ordered pairs, as in LL.

**3. Coloring, degree loss and the plaquette–high bound (5): correct.**

- *The coloring.* By enumeration, all 192 squares carry four distinct colors. So no face contains two bonds of one color, and those bonds integrate jointly in the original measure.
- *Degree loss.* For $k_e,l_e\ge1$, $k_e+l_e\le2k_el_e$. So the singly occupied degree is at least $n+m-2O$, and the heaviest color carries at least a quarter of it. Each integrated bond gives $a_i(4b)\le r^i$.
- *The first alternative in (5).* The high-only bonds have total degree $m-O$. Integrating among them leaves $\chi_1(U_P)$ fixed, so $\mathbb E[(\chi_1-m_*)V_l^*]=\mathbb E[(\chi_1-m_*)\tilde V_l^*]$ with $\|\tilde V_l\|^2\le M_lr^{2\lceil(m-O)/4\rceil}$ pointwise. Cauchy–Schwarz and (3) then give the first entry.
- *The second alternative in (5).* Since $l$ occupies at most $O$ bonds of P, at least $4-O$ bonds of P are absent from $l$. Conditioning on everything else fixes $V_l$ and gives $\delta_{4-O}$ via (2).
- *At O = 3 and O = 4.* At $O=3$ the second entry is $\delta_1^2$. At $O\ge4$ only the first entry is used. That is conservative, since a label such as $(2,2,0,0)$ on P would also allow $\delta_2$. The profile is nondecreasing, including the jump at $O=4$.

**4. Marked derivatives and moments (6)–(7): correct.**

- *Exact check.* On the theta graph (two vertices, three parallel bonds), exact enumeration of the coefficients $a_k$ reproduces both identities in (6) for every pair of bonds through degree 8, the factorial moment at $d=e$ included.
- *The moments.* It also reproduces $T$, $L$ and $J$ of (7) for the degree pairs (4,4), (4,6), (6,6), (6,8) and (8,8).
- *Negative control.* Omitting the diagonal terms $H_{ee}I_e+I_eH_{ee}$ changes $J$, for example 194,400 against 136,800 at (4,4). So a missed factorial correction would be caught.
- *Reversal bookkeeping.* By reversing walks, $R_{\gamma\alpha}=s_\alpha s_\gamma R_{\bar\alpha\bar\gamma}$. The sign ratio is $s_{\beta_0}s_{\beta_j}$, and both arcs of a bond carry the same sign. My replay does not use this identity: it takes the columns directly from propagation from all 384 arcs. Its agreement is therefore an independent check of the two-arc reduction.
- *Ordering.* The flux inversion is applied to $Z$, $I$ and $H$ before the moment products are formed.
- *The neutral degree-4 part is exactly the squares.* In the replay, $z_{4,f}=768$ for $f=0$ and 64 for each single-bit flux; 768 is $192\times4$ squares and 64 is $16\times4$ windings per direction.

**5. Summation by parts, monotonicity, factors and remainder: correct.**

- *Identity (8).* It is Abel summation, valid when $c$ is constant beyond $h$. The bounds $N_{\ge i}\le T$, $L/i$ and $J/[i(i-1)]$ are Markov inequalities on $O$ and $O(O-1)$, and $U_i$ is nonincreasing.
- *Where $c$ becomes constant.* At $O=h=(n+m)/2$, $c_{\rm un}=1$. For the plaquette–high cost, $O\le m=h$ because the plaquette label is 1 on four bonds.
- *Ordered pairs.* LL, HH and the remainder count ordered pairs, and PH and WH carry the factor 2.
- *The remainder.* Integral Cauchy–Schwarz gives $\|G_{kl}\|^2\le M_kM_l$ for every block with a degree above 48, the shifted squares included. This yields $2FR_\infty+R_\infty^2$, and odd degrees vanish because the graph is bipartite.
- *Monotonicity.* The sufficient expression is nondecreasing in $b$. This is not monotonicity of the true interacting cost.
- *The packed-integer bounds.* Row sums of $B^j$ are $5^j$. The parenthesis in (6) stays below $1176\cdot5^{48}<2^{122}$. The series of $Z$ is dominated by $(1-5t)^{-768}$, which gives at most $(5\cdot816)^{48}<2^{576}$. These bounds are correct, so there are no carries within 1024 bits, provided the packed reader holds only nonnegative tag counts, as the note states. I checked the bounds, not the packed code.

**6. Endpoint decisions and what they establish.**

The program [`Rust/exact-transfer/examples/ym_r428c_d2_replay.rs`](../../../../Rust/exact-transfer/examples/ym_r428c_d2_replay.rs) was written from the note without reading either reader. It propagates signed rows from all 384 arcs for each of the 8 seam masks ([output](../ledger/evidence/YM-R428c-D2-audit/replay.txt)).

The identities $\sum_eI=nz$, the neutral version of it, and $\sum_dH_{ed}=(n-1)I_e$ hold to $3\times10^{-15}$.

| β | Replay $C(\beta)$ | Note | Relative difference |
|---|---|---|---|
| 0.545 | 0.000885137887789 | 0.000885137887822 | $4\times10^{-11}$ |
| 0.642 | 0.012142285026809 | 0.012142285026991 | $1.5\times10^{-11}$ |
| 0.643 | 0.012525581423851 | 0.012525581423759 | $7\times10^{-12}$ |
| 0.659 | 0.021667283849667 | 0.021667283849994 | $1.5\times10^{-11}$ |
| 0.660 | 0.022516889209141 | 0.022516889209293 | $7\times10^{-12}$ |

- At 0.600 the five bracket terms agree to 12 digits. The largest difference is in the remainder ($3\times10^{-17}$ absolute), where binary64 cancellation in $\det^{-2}-1-F$ is expected.
- The grid scan returns 0.642 and 0.659.
- *What the agreement does and does not establish.* It shows that the reviewer's reading of (2)–(9) and the producers' arithmetic coincide. It cannot validate a formula that all three implementations share; findings 1–5 carry that.
- *Registration.* This CPU replay took seconds and was not preregistered, so it counts as an arithmetic cross-check, not a registered replay.

**What the tests do not say.**

- A failed sufficient test at 0.643 or 0.660 only fails a bound. It is no lower bound on κ and does not exclude the seed on this box.
- A pass shows $\kappa<\frac1{80}$ on this box at strong coupling only. The returning physical-scale seed concerns fixed physical length as the cutoff is removed, near $\beta\approx2.3$–2.4 for comparable boxes. These boxes say nothing there.

## Requested clarifications (not blocking)

1. In §1, state that nonneutral means vanish by the center flip, so shift zero on windings loses nothing.
2. In (5), note that for $O\ge4$ only the first entry is used. This is conservative, since $\delta_{j}$ for the absent bonds would also be available.
3. In §6, record that one reader is the same model family as this reviewer, and that the readers are Python. A Rust replay now exists as a third implementation.

## Labels

| Statement | Label |
|---|---|
| Findings 1–5 | **reproduced** by independent derivation, conditional on D (accepted in R-106) |
| Coloring, square counts, moment identities | **reproduced** by exact enumeration, with negative controls |
| Endpoint values and decisions | **reproduced** by an independent binary64 implementation |
| Any physical-scale or continuum statement | **inconclusive**: not addressed by this box |
