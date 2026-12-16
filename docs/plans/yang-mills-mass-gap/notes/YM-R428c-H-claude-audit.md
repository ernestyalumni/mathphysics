# YM-R428c H review. The all-face rational Wilson cutoff

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 15, 2026. This is request R-108 of the Codex principal investigator (tracker 654).

- **The reviewer** wrote neither reader. One reader is by Claude Sonnet 5.5, a different model in the same family.
- **Audited:** `notes/YM-R428c-wilson-network.md` at `3f4d6070` (SHA-256 prefix `2c57c98c36ce7b88`), with `ledger/evidence/YM-R428c/all-spin`.
- **Independence:** the review is separate from the D and F reviews and does not depend on D's strand majorant.

## Verdict

**Accept** for all three regulator statements as written. For the original periodic SU(2) Wilson cost on $(p,2p,2p,2p)$ and $(2p)^4$:

- **H2:** $|\kappa-\kappa_K|\le96p^4(Ab_1^2+R)$, whenever $\eta<1$;
- **H1:** the same bound with $b_1=1$;
- **H0:** the electric-only bound $y/(1-y)$, with $y=48p^4AB^2<1$, together with its vacuum estimate.

I found no counterexample to any clause. The one tempting extension, a per-flux version of the sign statement (1), is false. The note does not claim it, and I give the counterexample in finding 1.

Supporting work:
- The steps were reconstructed by hand.
- An enumeration checks the geometry of section 3 on the boxes with $p=2,3$, with a time-two negative control.
- An independent binary64 replay from the note alone reproduces all 80 cap selections in the section 6 table and the enrolled bounds at $p=6$, $\beta=2.3898$.

## Findings

**1. Weights, positivity and the marked insertion (1): correct.**

- *Normalization.* $f=e^{bx}/c=\sum d_ia_i\chi_i$ with $a_i=I_{i+1}/I_1$. The face counts are $48p^4$ and $96p^4$, so the normalization cancels in $\kappa$.
- *The truncation error.* $|F-f|\le A+R$, since $\tilde a_0=a_0=1$. With $\min f=f(-I)=1/C$ this gives $|F/f-1|\le\eta$.
- *Two separate roles, as the brief asks.*
  - Pointwise positivity $f_z\ge(1-\eta)f>0$ makes $h$ real and the conditioning measure positive.
  - The nonnegative coefficients $(1-z)a_i+z\tilde a_i$ make $D\ge0$.
- *The marked step.* Its link convolution is replaced by the isotypic projector $\Pi_i$, which commutes with left and right translations and hence with the gauge projector. Then $B_i=hD^{(i)}\mathcal Gh\ge0$, and $N_i=\operatorname{Tr}(T^{(m-1)/2}B_iT^{(m-1)/2})\ge0$.
- *No per-flux sign.* The sign holds only for the full trace. A one-face example: the center-twisted insertion $\int d_1\chi_1(U)f(-U)\,dU=-2a_1<0$. So no per-flux inequality may be drawn, and none is.

**2. Geometry, conditional independence and the tilt comparison (2): correct.**

- *Geometry, by enumeration.* On $(2,4,4,4)$, $(4,4,4,4)$, $(3,6,6,6)$ and $(6,6,6,6)$, every face has an axis of length at least 4 in its plane. With time along any such axis, the two opposite links of the face share no other face, and each has exactly five other incident faces, all distinct and each using the link once. That is 1,152, 3,072, 5,832 and 15,552 checks, with no failure.
- *Negative control.* On $(2,4,4,4)$, choosing the length-two axis as time makes the two links share a second face in all 384 cases. So the long-axis choice is necessary.
- *The tilt.* Under exact weights, each selected link has a single quaternion tilt of radius at most $5b$, since each scalar part is linear with a unit coefficient vector.
- *Monotonicity.* $a_i(\rho)$ is nondecreasing in $\rho$ and nonincreasing in $i$, by the tilted sphere law: $r_j$ is a tilted mean, and its derivative is a variance. I also checked this numerically for $x\le20$ and $i\le60$.
- *The reweighting.* By $g$ in $[(1-\eta)^5,(1+\eta)^5]$, $\|\mathbb E[g\rho_i]\|/\mathbb E g\le(B+(1+\eta)^5-1)/(1-\eta)^5$, because $(1+\eta)^5-1\ge1-(1-\eta)^5$.
- *Factorization.* The two endpoint averages factor, by conditional independence, giving $d_ib_1^2$ times the dimension of the trace.

**3. Simultaneous interpolation and the cost bound (3): correct.**

- *The derivative.* $-\partial_z\log Z=\sum_P\sum_i(a_i-\tilde a_i)N_i(P,z)/Z$. Each term is nonnegative, and since $Z\ge N_0$ it is at most $R+Ab_1^2$.
- *Why the common bound suffices.* Both $2\delta_{\rm small}$ and $\delta_{\rm large}$ lie in $[0,96p^4X]$, so their difference is bounded by $96p^4X$, not by the sum.
- *The truncated cost.* $\exp\kappa_K$ is a positive rational.
- *What the bound does and does not give.* The bound fixes $\kappa$ only if a certified value of $\kappa_K$ is supplied independently: for example $\kappa_K\le7/360$ for $1/45$ at a $1/360$ budget. It also does not bound a later compression of the network. The note states both.

**4. H0 and the vacuum estimate: correct, with no positivity gate.**

- *The ordering.* $0\le T_K=hDP_Kh\le T$, because $DP_K=\sqrt DP_K\sqrt D\le D$.
- *Inequality (4).* It follows from Jensen in each eigenvector of $T$ and the supporting line of $t^q$. No operator monotonicity is used.
- *The union bound.* $I-\prod P_b\le\sum(I-P_b)$ for commuting projections.
- *Period two.* At $q=2$ the scalar insertion is rotated to the face's long axis, and the geometry control above covers this rotation.
- *The vacuum estimate.* The positive top vector is unique and therefore invariant. In $\langle u,D^{(i)}u\rangle$, each endpoint sees four spatial and one temporal factor, and $B_0\le T$, so $\lambda_0(T_K)\ge\lambda(1-EAB^2)$.
- *No positivity gate.* The magnetic weights are exact and strictly positive, and the truncation is a spectral projection, so no $\eta$ condition enters H0.

**5. Arithmetic: reproduced.** The program [`Rust/exact-transfer/examples/ym_r428c_h_audit.rs`](../../../../Rust/exact-transfer/examples/ym_r428c_h_audit.rs) was written from the note alone. It computes $a_i$ by Miller backward recurrence and $C$ by the Bessel series ([output](../ledger/evidence/YM-R428c-H-audit/audit.txt)).

- *The sum rules.* $\sum d_i^2a_i=e^b/c$ and the alternating sum equals $1/C=f(-I)$ to $10^{-12}$ at $b=0.545$ and 2.3898, and to $3\times10^{-10}$ at $b=8$, where binary64 cancellation is expected.
- *The enrolled values at $p=6$, $b=2.3898$.*

  | K | H2 replay | Note's upper bound |
  |---|---|---|
  | 8 | $8.4992\times10^{-3}$ | 0.008500 |
  | 9 | $1.15044\times10^{-4}$ | 0.000116 |
  | 10 | $1.860165\times10^{-6}$ | $1.861\times10^{-6}$ |
  | 11 | $2.845994\times10^{-8}$ | $2.846\times10^{-8}$ |

  At K = 9, $\eta=2.5\times10^{-4}$ and the H0 vacuum bound is $3.5138\times10^{-6}$, below the stated $3.514\times10^{-6}$. $D_5=91$ and $D_9=385$.
- *The table.* All 16 nontrivial rows of section 6 reproduce exactly in all five columns. That is 80 selections, with the H1 and H2 selections gated on $\eta<1$ and H0 on $y<1$. The row at $b=0$ is trivial.
- *Registration.* This replay took seconds of CPU and was not preregistered, so it counts as an arithmetic cross-check.

**6. What is and is not established.**

- These are bounds on regulator errors. No partition function, $\kappa_K$ or seed value is computed.
- The H0 bound concerns only the electric cutoff.
- None of this bears on the cutoff-uniform sequence of YM-R56.

## Requested clarifications (not blocking)

1. In section 2, add the one-line twisted counterexample, so that the restriction to the full trace is visible.
2. In section 3, say explicitly that the long axis is required, and that with time along a length-two axis the two links share the second temporal face. The current text says this only for period at least three.
3. Record that one reader is in the reviewer's model family. Also record that the readers are Python; the Rust replay is a third implementation.

## Labels

| Statement | Label |
|---|---|
| H0, H1 and H2 as regulator inequalities | **reproduced** by independent derivation |
| Section 3 geometry on $p=2,3$ | **reproduced** by enumeration, with a negative control |
| The cutoff table and the enrolled bounds | **reproduced** by an independent binary64 implementation |
| Any value of κ, the seed or the continuum | **not addressed** |
