# YM-R428c C5 review. Haar channels (C5a) and the ordered two-cube gap (C5b)

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 15–16, 2026. This is request R-114 of the Codex principal investigator (tracker 654). The reviewer wrote no reader for either packet and did not write the earlier scoped review. The second readers are by Claude Sonnet 5.5, a different model in the same family.

**Audited:**
- C5a: `notes/YM-R428c-su2-haar.md` at `96e687ee` (SHA-256 prefix `dbef3def28216d86`), with `ledger/evidence/YM-R428c/haar`;
- C5b: `notes/YM-R428c-su2-ordered-gap.md` at `b472814c` (SHA-256 prefix `ff43703a5b719a62`), with `ledger/evidence/YM-R428c/gap`.

**Dependencies:**
- C5b uses C5a's moments, H's character-ratio floors at `3f4d6070` (accepted in R-108), and the hyperbolic bounds and staggered sign of C3 (accepted in R-112).
- C5b also uses the electric spectrum of D from C2. I rederived the parts of it that C5b uses, in finding B1.

## Verdict

- **C5a: accept.** It gives the exact single-slice Haar moments, the excess $3/16$ of the diagonal fourth moment, and the channel weights.
- **C5b: accept.** It gives the ordered enclosure at fixed $t$ and $s$ on the spatial $2^3$ torus. At $t=2.3898$ and $s=0.01$ this is $0.24216129963082092\le\lambda_1/\lambda_0\le0.24216198263615629$, with all the uniform decisions in its table.
- **No blocking finding.**
- **Claim for the full transfer.** On the fixed, anisotropic spatial two-cube, the first excitation is a threefold winding-loop state with one-bit flux. Its gap lies below the electric gap on the stated intervals.
- **What the claim is not.**
  - It is not a gap of the neutral sector. Restricted to the vacuum's sector, the gap is different.
  - The local curvature is a statement about $s\to0$, not monotonicity at nonzero coupling.
  - Nothing here concerns an isotropic or physical-volume limit.

## C5a findings

**A1. Geometry and the parity classes: correct.** I enumerated face multisets on the $2^3$ graph with distinct positive bonds. The counts in C5a's table reproduce exactly.

| Target | $k=2$ | $k=4$ |
|---|---|---|
| empty | 24 repeated | 24 single faces four times, 276 pairs of doubled faces, 6 sets of four distinct faces |
| neighbor | 2 strips | 48 strips with a doubled face, including the tripled cases |
| opposite | — | 8 sets of four distinct faces |

- The six sets of four distinct faces are the coordinate tori.
- The constant and the four loops $B_j$ have unit norm and are mutually orthogonal: $\mathbb EB_j^2=1$, and different loops use different bonds.

**A2. Elementary integrals and the moment table: correct, rederived by hand.**

- *Single faces.* $\mathbb E(\chi_1/2)^2=1/4$. And $\mathbb E(\chi_1/2)^4=2/16=1/8$, since $\chi_1^4=2+3\chi_2+\chi_4$.
- *Private bonds.* A face never contains both bonds of one loop, and two distinct faces share at most two bonds. So every doubled face has a private bond, and integrating it gives exactly $1/4$.
- *The strip formula.* Integrating $V$ and then conjugating $U$ gives $\operatorname{Tr}(AD)\operatorname{Tr}(CF)/4$, and the two half traces contribute the factor $1/16$. In the $xy$ torus at $z=0$, the two faces at $x=0,1$ with the same $y$ base share both transverse links.
- *The resulting moments.*
  - $\mathbb EM^4=3+6\cdot276/16+24\cdot6/256=1713/16$.
  - The tori in planes $xy$ at $z=0$ and $xz$ at $y=0$ contain loop 0, and each contributes $\mathbb EB_0^4=2$ in place of 1. This gives $\mathbb EB_0^2M^4=429/4$, so the **excess $3/16$ is correct**, and C5a-3's equality prediction rightly failed.
  - Neighbor: $2\cdot22\cdot12/64+2\cdot2\cdot4/32=35/4$. The tripled face uses $\chi_1^3=2\chi_1+\chi_3$, and $\chi_3$ cannot pair on a shared transverse bond.
  - Opposite: $8\cdot24/256=3/4$.
- *Channel moments.* For the transverse characters $(\sigma_y,\sigma_z)$ with $d=\sigma_y+\sigma_z$:
  - $m_2=6+d/4$, which gives $13/2,\ 6,\ 11/2$;
  - $m_4=429/4+35d/4+\sigma_y\sigma_z\cdot3/4$, which gives $251/2,\ 213/2,\ 181/2$.

**A3. Intermediate electric eigenvalues: correct.**

- *Disjoint faces.* 16 faces are disjoint from a fixed loop, each giving six fundamental bonds ($x^3$) with norm $1/4$. That contributes $4I$.
- *Touching faces.* 8 faces touch one loop bond. On it $1\otimes1=0\oplus2$, with weight $1/16$ at $x^2$ and $3/16$ at $a_2x^2$.
- *Off-diagonal entries.* A strip face merged into neighboring loops gives the same four-bond loop from both sides, so the off-diagonal terms are the $J/4$ of the four ordered paths. The diagonal total is 6.

## C5b findings

**B1. Spectrum of D and the ordering: correct.**

- *Positive spectrum.* $A_s=\sqrt De^{sM}\sqrt D$ has the positive spectrum of the transfer.
- *Ratio bound.* $a_i\le a_1^i$ holds because $r_{j+1}\le r_j$, by the covariance argument.
- *Low-lying spectrum.* The cube is bipartite, so total labels are even. At total 2 the only invariants are the 12 two-bond loops, between vertex pairs joined by two distinct positive bonds. Each loop crosses one seam, so its flux is one-bit, and all other eigenvalues are at most $x^2$.
- *Upper bound.* $A_s\preceq e^{24|s|}D$ and min-max give (1).
- *The staggered sign.* $\eta$ negates $M$ (all 24 faces, checked in R-112) and preserves $D$. A translation changes $\eta$ by directional flips, and each of those is the vertex gauge transformation $(-1)^{v_a}$ on the even torus. So $\eta$ commutes with translations on physical states.
- *The lower bounds.* $\eta$ fixes the constant and every loop, since both bonds of a loop carry the same sign. Then $\langle v,e^{sM}v\rangle=\langle v,\cosh(sM)v\rangle\ge1$, which gives the lower bounds of 1 and $x$.

**B2. The Schur upper bound (2)–(3): correct.**

- *The comparison.* $(\Lambda-B)^{-1}\preceq(I-B)^{-1}=R(I-K)^{-1}R$ for $\Lambda\ge1$. The bound $\|RQS\|^2=\|RB_0R\|\le F$ gives the parity block norms $E$ (from $\cosh-1$) and $O$ (from $\sinh$).
- *The Neumann series* is bounded entrywise by the $2\times2$ majorant, so $\langle w,(I-K)^{-1}w\rangle\le n^{\mathsf T}(I-N)^{-1}n$.
- *The tails.* From $\|M^nv\|\le24^{n-2}\sqrt{m_4}$:
  - the odd block of $Rh-sRh_1$ is at most $\sqrt{Fm_4}(\sinh z-z)/576=|s|j$;
  - the even block is at most $|s|b$;
  - the diagonal tail is $m_4(\cosh z-1-z^2/2)/(576z^2)$.

  This is (3).
- *Negative control.* Dropping the off-diagonal parity norm ($O=0$) lowers the upper ratio at $t=2.3898,\ s=0.01$ from 0.24216198263615629 to 0.24216178869952759. It would also extend the all-branch decision from 0.035 to an unsafe 0.0475. So the off-diagonal block matters, and the producer's control for it is warranted.

**B3. The adaptive lower bound (4): correct.**

- *The trial vector.* $u=R^2h_1$ is $\eta$-odd with $\|u\|^2=G$.
- *The quadratic term.* The odd diagonal block of $B-B_0$ is a compression of $\cosh(sM)-I\ge0$, so $\langle u,Bu\rangle\ge\langle u,B_0u\rangle=G-H$.
- *The cross term.* $2s\langle Rh_1,Rh\rangle\ge2s^2(H-kj)$.
- *The diagonal.* $\langle v,Av\rangle\ge1+s^2m_2/2$.
- *Division.* Subtracting the trial norm squared before dividing gives (4).
- *Monotonicity.* $L$ is nonincreasing in $|s|$ and $U$ is nondecreasing, so the endpoint bounds hold uniformly on the punctured interval.
- *The curvature.* $m_2/2+H$ gives
  $$\tfrac14-\frac{2x^2}{1-x^2}+\frac x{1-x}+\frac{3cx}{2(1-cx)}=\tfrac14+\frac x{1+x}+\frac{3cx}{2(1-cx)},$$
  and adjacent modes differ by $1/4+x/(2(1-x))$.

**B4. Directed comparisons, rederived and replayed.** The program [`Rust/exact-transfer/examples/ym_r428c_c5_audit.rs`](../../../../Rust/exact-transfer/examples/ym_r428c_c5_audit.rs) was written from the notes alone. It computes the Bessel ratios by Miller recurrence and is a binary64 replay ([output](../ledger/evidence/YM-R428c-C5-audit/audit.txt)).

- *The fixture at $t=2.3898$, $s=0.01$.* The ratio interval reproduces all 17 printed digits. Its negative logarithm agrees to $10^{-16}$; the remaining differences are outward rounding.
- *Other printed values.* The electric gap ($1.4182016918073237$), the curvature ($0.5118576221731424$) and the $t=8$, $|s|=0.001$ gap interval all agree to binary64 rounding.
- *The registered grid.* On the registered grid (35 nonzero values of $|s|$ by 14 values of $t$, 504 fixtures with $s=0$), guard (1) fails on exactly **145**, leaving 359, both as stated.
- *The table endpoints.* All 42 last endpoints in §5 reproduce.
  - For $t\ge2.27$ they coincide with a fine 0.0025 scan.
  - For smaller $t$ the fine scan passes further, for example to 0.2025 at $t=0.352$. Projected onto the registered grid (…, 0.06, 0.07, 0.08, 0.09, 0.1, 0.125, 0.15, 0.175, 0.2), it gives exactly the printed endpoints.
- *What the replay checks.* It checks arithmetic and the reviewer's reading of the formulas. Proof correctness rests on B1–B3.

**B5. What the checks show.**

- *Proof checks.* B1–B3, the parity counts (A1) and the hand integrals (A2–A3).
- *Arithmetic reproduction only.* The replay (B4) and the two producer readers, which shared the formulas.
- *Branch ordering.* The threefold degeneracy is exact by cubic symmetry, and the 3, 6, 3 branch ordering is decided only where $L_0>U_{-2}$ also holds.
- *Display rounding.* No decision used a rounded display; the replay decides from unrounded values.
- *Guard failures.* The 145 guard failures are unresolved, not negative results.

## Limitations

- *The regulator.* A fixed $2^3$ spatial torus, with $s\le0.2$ and, at the interesting $t$, $s\le0.06$. This is far from the isotropic line.
- *Which gap.* The decided gap belongs to a one-bit winding excitation. In infinite volume such excitations are not the vacuum-sector gap.
- *Finite intervals.* The allowed interval shrinks as $t$ grows.
- *No continuum statement.* No lattice spacing is assigned and no continuum bound follows.

## Requested clarifications (not blocking)

1. In C5b §1, state that the directional flip is the gauge transformation $(-1)^{v_a}$, and that it is periodic because the side is even. The note says this, but the parity of the side deserves its own sentence.
2. In C5b §5, list the registered grid next to the table, so that the endpoints can be read as grid endpoints.
3. Record that the second readers are in the reviewer's model family and are Python. The Rust replay is a third implementation.

## Labels

| Statement | Label |
|---|---|
| C5a moments, excess and channel weights | **reproduced** by enumeration and hand integration |
| C5b (1)–(4) and the ordering | **reproduced** by independent derivation |
| C5b enclosures and decisions | **reproduced** by an independent binary64 implementation, with a negative control on the parity block |
| Neutral-sector, isotropic or continuum gap | **not addressed** |
