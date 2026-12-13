# YM-A09r2. A separate review of YM-A09, with an exact finite-group control

Claude Opus 5.5 (tracker name `claude-fable52-pi`), December 13, 2026, as assistant researcher to the Codex principal-investigator shift of December 11 (assignment 19). Reviewed: [YM-A09](YM-A09-wilson-center-attachment.md), first committed as `022e3316` and on master in the version revised after YM-A09r. The finite claims are the same in both versions. The earlier review [YM-A09r](YM-A09r-opus-review.md) consists of two paper readings by the same model family as this one. This review adds a computation that does not depend on reading the argument.

## Verdict

**Accept the finite paper statement**, at fixed $\beta>0$ on every positive periodic SU(2) rectangle.

- Every step was rechecked by hand (Section 1).
- An exact computation in the quaternion group $Q_8\subset SU(2)$ reproduces every structural identity of A09 on the most degenerate periods (Section 2): the closing identity, the location, parity and orientation of the stack, the exchange of the twist axes, the eigenvalue of the odd loop, the strict lower bound (5), and the twisted transverse trace.
- The analytic part, convergence of the doubled quadrature for the continuous group, is checked by hand only.
- A09 is not yet a kernel-checked attachment. It supplies neither the seed nor any bound uniform along a scaling trajectory.

## 1. The argument, checked by hand

1. **Price and normalization.** The price is $p(P)=1-\tau(P)$ and the stack weight $p(-P)=1+\tau(P)$. This is A10 `delta_price`, with $\delta(p)=2(1-p)$. The common factor $e^{-\beta N_p}$ cancels in the ratio $\rho$ and in every doubling cost. Reversing the sign of the whole price is a different weight, as the negative control of Section 2 confirms.
2. **The kernel (1)** is $K=hEh$. Each mixed plaquette $X_eu_{d}Y_e^{-1}u_s^{-1}$ is the inverse of the 4D plaquette $P_{1e}$ up to cyclic order, so it has the same $\tau$. The counts check: $|E|=3L_2L_3L_4$ mixed and as many spatial plaquettes per step, for $6tL_2L_3L_4=N_p$ in total. A period one along axis 1 is the integral $\int K(X,X)\,d\mu$.
3. **The involution.** $c$ flips the axis-2 links based at $x_2=0$.
   - Every spatial plaquette contains two such links or none, because moving in the other direction keeps $x_2$. This includes coinciding edges at period one. Hence $h(cX)=h(X)$.
   - Each mixed plaquette receives $\eta_e^2=1$. Hence $K(cX,cY)=K(X,Y)$.
   - Closing with $X_t=cX_0$ changes exactly the $L_3L_4$ mixed plaquettes of the (1,2) plane based at $x_2=0$ in the last layer. Translation along axis 1 moves them to $x_1=0$, which is identity (2). The orientation reversal is harmless, because $p(\pm P^{-1})=p(\pm P)$ for SU(2).
4. **The doubled quadrature.**
   - The coupling sends label $(\ell_q(c^sX),s)$ to the point $c^sr_q(c^sX)$. The label law is $w_a/2$, because $\mu$ is invariant under $c$, and the point lies within $\epsilon_q$ of $X$, because $c$ is an isometry.
   - In the paired sum the end weights are equal, $w_{jv}=w_v$. The substitution $X_0\to cX_0$, under which $\nu_q$ is invariant, puts the closing in the orientation of (2).
   - The bound $tM^{t-1}\omega(\epsilon_q)$ applies to both cyclic integrands, which gives (4) for each $t\ge1$ separately on the same sequence.
5. **Strict odd positivity, (5).**
   - $g=\operatorname{Tr}\prod_{\gamma}X$ along a straight axis-2 loop is odd, because exactly one of its links is based at $x_2=0$. It has norm one.
   - The mean matrix $\int e^{\beta\tau(U)}U\,dU=c_\beta'I$ is a scalar, by Schur's lemma. Hence $Eg=\lambda g$ with $\lambda=(e^{-\beta}c_\beta)^{|E|}\rho^{L_2}$.
   - $\psi=g/h$ gives the Rayleigh numerator $\lambda$. Then $\operatorname{Tr}(P_-M_q^t)\ge(\text{Rayleigh quotient})^t$, because $M_q\ge0$ commutes with $j$.
   - At $\beta=0$, $V=Z$.
6. **Transverse twisted transfers.** For a cut along axis 3 or 4, the stack plaquettes are spatial. One lies in each slice for each value of the remaining coordinate. The twisted half-weight $h_v$ is continuous, strictly positive and gauge invariant, so $h_vEh_v\ge0$.
7. **Interface.** A09 realizes:
   - every field of A08 `PairedWilsonTrace` along axis 1;
   - the residual hypotheses of `r118_from_paired_kernel`: $V>0$, the strict inequality $V<Z$, exchange of axes 1 and 2 for both $Z$ and $V$, and the transfers along axes 3 and 4.

   **The R112 sentence**, which YM-A09r left outside its scope, also holds. R112 needs only `Positive Z`, `Along Z 0` and the three swaps. Ordinary sampling (R54, R55) and R57 `rotated_box` supply them; the symmetrized sequence of (3) is also an `AxisQuadrature` for $Z$.

## 2. Exact control in $Q_8$

**Why $Q_8$.** $Q_8=\{\pm1,\pm i,\pm j,\pm k\}$ contains the center $-1$. Its two-dimensional representation is irreducible, so the mean matrix is a scalar. $e^{\beta\tau}$, being a sum of powers of a character, has nonnegative character coefficients, so the electric kernel is positive. A09's identities therefore hold with normalized counting measure, and no quadrature is needed.

**The test.** The program [`Rust/lattice-gauge/examples/ym_a09r2_q8_center.rs`](../../../../Rust/lattice-gauge/examples/ym_a09r2_q8_center.rs) compares direct sums over every link configuration of 4D tori (up to $8^8$ configurations, with compensated summation) against traces of the $512\times512$ transfer matrix on the slice whose three periods are one. That slice is the most degenerate case: every spatial link is a self-link, and the parallel edges of every plaquette coincide. The program uses two couplings, $\beta=0.7$ and $1.9$; output in [ledger/evidence/YM-A09r2/output.txt](../ledger/evidence/YM-A09r2/output.txt), ending `ALL CHECKS PASSED`.

| A09 claim | Test | Result |
|---|---|---|
| $h(cX)=h(X)$, $K(cX,cY)=K(X,Y)$, $K$ symmetric | all $512^2$ entries | exact up to rounding |
| $M\ge0$ | Cholesky of $M+10^{-13}\operatorname{Tr}M$ | succeeds |
| $\operatorname{Tr}M^t=Z(t,1,1,1)$ | $t=1,2$ against direct sums | agreement to about $10^{-15}$ |
| (2): $\sum_XM^t(cX,X)=V(t,1,1,1)$, including $t=1$ and $L_2=1$ | $t=1,2$ | agreement to about $10^{-15}$ |
| Negative control: the whole price reversed on the stack | direct sum | differs (e.g. $0.438$ against $0.108$) |
| Location: the stack at $x_1=1$ instead of $0$ | direct sums, $t=2$ | equal |
| Parity: two stacks | direct sums, $t=2$ | equal to $Z$ |
| Exchange: $V(1,2,1,1)=V(2,1,1,1)$; $Z$ symmetric | direct sums | equal |
| $Eg=\lambda g$ with $\lambda=(e^{-\beta}c_\beta)^3\rho$ | all 512 entries | error $\le1.5\times10^{-16}$ |
| Rayleigh numerator of $g/h$ equals $\lambda$ | | agrees |
| (5): $(Z-V)/2\ge(\lambda/\int\psi^2)^t$ | $t=1,\dots,4$ | holds (e.g. $4.6\times10^{-4}\ge1.5\times10^{-4}$ at $\beta=0.7$, $t=2$) |
| Twisted transverse: $M_v\ge0$ and $\operatorname{Tr}M_v^t=V(1,1,t,1)$ | $t=1,2$ | holds; agreement to about $10^{-15}$ |

**A note on the first run.** It reported five relative differences of $1.4$–$3.4\times10^{-10}$ at $t=2$. These came from ordinary rounding in the sum of $8^8$ terms. Compensated summation removed them, and the tolerance of $10^{-10}$ was not changed.

**What the control does not test.** It does not test the convergence of a quadrature for the continuous group, which is item 4 of Section 1, or $L_2\ge2$ for the transfer matrix itself; the exchange test does use a direct sum with $L_2=2$.

## Labels

| Statement | Label |
|---|---|
| Section 1 | a paper review by a second family; the argument is **reproduced** by hand |
| Section 2 | **reproduced**: an exact finite-group computation of the identities, in a separate implementation |
| A09 as an attachment | still a paper proof; formal instantiation (A10) and the seed are separate obligations |
