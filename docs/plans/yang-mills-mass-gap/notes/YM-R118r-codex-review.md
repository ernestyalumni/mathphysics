# YM-R118r — Independent review of the wide-torus area law

## Result

**Accept with corrections.** At `e3eac2d2`, the title and Result items 1–5 of YM-R118 follow under the stated seed $\kappa(t)\le1/80$. The Wilson-loop estimate uses the actual flux ratio on a half-period box. It gives a positive area exponent in every local limit point of the specified sequence at fixed lattice spacing.

**Substantive finding.** Result 6 understates the conclusion. The same induction gives $\rho\le R_k$ for **every pair of dyadic transverse widths between $2t$ and $2w_k$**, including unequal pairs. The Wilson bound therefore holds on periodic four-dimensional cubes. Every limit point along these cubes obeys it in all six coordinate-plane orientations simultaneously. Uniqueness remains open.

**Minor findings.** Proposition 5 needs a bound on the terms after the first term of its square recurrence. Its constant survives. One small numerical vortex signal loses about $9\times10^{-6}$ in relative precision. The printed near-equality of the two sides of Lemma 1 does little to test its quadratic correction. Separate the $1/80$ scale from the November $1/45$ scale and retain the program's paper-proof labels.

**Fatal findings.** None. The weakest step as written is the summation in Proposition 5(iii). The repairs, including the extension to cubes, are given below.

## Labels

| Statement | Status of the evidence |
|---|---|
| `transverse_growth`, `two_step`, `closing`, `wide_induction` under their abstract hypotheses | **kernel-checked** in the author's archived run. Source, declarations, SHA-256 and transcript compared here. |
| Cost arithmetic, identities, use of the tube theorem, transverse transfer and finite-volume consequences | **reproduced** by independent derivation below. The Wilson theorem and Proposition 5 retain **conjectured** as paper theorems under the README truth standard. The review supplies neither a Wilson instantiation in Lean nor human expert acceptance. |
| Two original Rust runs | **verified** for replay of the named finite computations. Both stdout files agree byte for byte. Absolute precision of a small difference is a separate question. |
| Independent partition sums, finite spectral search and checks of the width indices | **reproduced** results of the specified finite calculations. Integer coefficients and floating evaluations are distinguished below. |
| Extended width induction, cubic consequence and optimal spectral cutoff | **conjectured** under the paper-proof rule. Proofs and independent computational checks below. |
| Priority, uniqueness, the physical seed and a continuum mass gap | **inconclusive** here. |

## Evidence

Paths below are relative to the Yang–Mills plan unless qualified. All object-file citations refer to `e3eac2d2`. Commands, finite comparison criteria and receipts are in `ledger/evidence/YM-R118r/README.md`.

### 1. Lemma 1 from the dyadic costs

Here is the derivation recorded before reading the author's proof. At time $2^s l$ write $f_s=\log Z$, $g_s=\log Z^v$, $d_s=f_s-g_s$, $u_s=2f_s-f_{s+1}$ and $v_s=2g_s-g_{s+1}$. Assume $d_s,u_s,v_s\ge0$, and $v_{s+1}\le(29/50)v_s^2$ whenever $v_s\le1/9$. If $Q=u_0+d_1\le1/9$, then
$$
 d_i\le2^{i-1}(d_1+3Q^2/10),\qquad i\ge1 .
$$
Indeed subtraction gives $d_{s+1}=2d_s+v_s-u_s$ and $v_0=Q-2d_0\le Q$. The sharp estimate first gives $v_1\le(29/50)Q^2$. Whenever $v_s\le1/9$, the estimate gives $v_{s+1}\le(29/450)v_s\le v_s/15$. This also preserves eligibility at the next step. For $h=15/29$, $1+h/15=2h$, whence
$$
 d_{s+1}+h v_{s+1}\le2(d_s+h v_s).
$$
Start at $s=1$ and discard the nonnegative last cost. The surplus at the start is at most $h(29/50)Q^2=3Q^2/10$. This covers zero costs. An upper bound for $u_0+d_1$ can replace its actual value. YM-R118:71–82 obtains the same identity, sign and potential, with the stronger invariant $v_s\le29/4050$ for $s\ge1$. The value $d_1$ used in the induction below comes from an estimate already established on a different box.

#### How far the spectral hypothesis can be relaxed

For actual positive spectra there is an independent proof with a sharp test of the cutoff. Absorb $l$ into the eigenvalues. Normalize the twisted spectrum by its largest entry and denote the remaining entries by $r_i$, their sum by $s$, and their squared sum by $b$. Then $v=2\log(1+s)-\log(1+b)\le Q$. The largest normalized probability bounds the purity from above, so $s\le e^v-1$. Also $b\le s^2$, giving $2s/(1+s^2)\le e^v-1$. For $0\le v\le Q<\log2$ we have $s<1$, and hence
$$
 s\le r(Q)=\frac{e^Q-1}{1+\sqrt{1-(e^Q-1)^2}} .
$$
For $m=2^{i-1}$, the trace-power inequality gives $f(2m)\le m f(2)$. Keeping just the twisted top eigenvalue gives $g(2m)\ge m[g(2)-\log(1+b)]$. Thus
$$
 d(2m)/m-d(2)\le H(Q):=\log(1+r(Q)^2).
$$
This upper bound for the excess is sharp in the limit $m\to\infty$. Take the ordinary spectrum $(1+r)$ and the twisted spectrum $(1,r)$, with $0<r<1$. Power sums are ordered at every integer time, with equality at time one. Here $Q=\log((1+r)^2/(1+r^2))=d(2)$, and the excess is precisely $\log(1+r^2)-\log(1+r^{2m})/m$. A small upward perturbation of the ordinary eigenvalue makes the ordering strict and preserves any strict violation.

The largest threshold, with coefficient $3/10$ kept fixed, is the first positive solution of $H(Q)=0.3Q^2$, approximately **0.167382667879**. To see uniqueness below $\log2$, parameterize by $r$ and put $y=2r/(1+r^2)$, $Q=\log(1+y)$, $H=\log(1+r^2)$. For $0<r<1$,
$$
 \frac{H'}{2H}\ge\frac1{r(1+r^2)},\qquad
 \frac{Q'}Q\le\frac{y'}y=\frac{1-r^2}{r(1+r^2)} .
$$
These follow from $\log(1+r^2)\le r^2$ and $\log(1+y)\ge y/(1+y)$. Thus $H/Q^2$ increases strictly from $1/4$ to $1/\log2$. In particular $Q=0.16$ is admissible, while $Q=0.17$ gives a finite counterexample. Degeneracy at the top of either spectrum forces $Q\ge\log2$ because purity is at most the largest probability and $Q\ge u_0,v_0$.

The cutoff of the **abstract cost axioms** has a different answer. For any $Q>1/9$ set $f=0$, $g(1)=0$, $g(2)=-Q$, $g(4)=-2Q-M$, and continue linearly in length along this dyadic chain after 4. Set $g=0$ on all other odd-part chains and at zero. Its successive costs on the first chain are $Q,M,0,\ldots$. With $M>\max(1/9,0.6Q^2)$ it satisfies `Tr` and violates the proposed extension at time 4. A theorem above $1/9$ uses additional spectral information.

#### Attempted spectral counterexamples

`spectra.rs` tests 20,000 deterministic pairs with positive entries, including repeated subleading entries and repeated maxima. The ordinary spectrum is rescaled to ensure ordering on all tested dyadic times. Beyond the last time, monotonicity of the twisted $\ell^p$ norm and the retained ordinary top eigenvalue ensure ordering. Additional extremal and degenerate pairs test chosen $Q$ directly. Each pair was tested at $i=1,\ldots,12$. All ratios below are left side divided by the entire stated right side.

| $Q$ for the extremal pair | Largest observed ratio |
|---:|---:|
| 0.000010 | 0.999999500027 |
| $1/9-10^{-8}$ | 0.997970637672 |
| $1/9+10^{-8}$ | 0.997970637995 |
| 0.16 | 0.999599999593 |
| 0.17 | **1.000152063398** |
| 0.20 | 1.002294361690 |
| $\log2$ (two equal twisted eigenvalues) | 1.655301457315 |

Of 43,692 comparisons satisfying $Q\le1/9$, the maximum was **0.999999500027**. The maximum over the whole search was **3.849692638418** at $Q=0.727967773242$, $i=12$, outside the hypothesis. The entire ratio can approach one even when the quadratic coefficient has slack. For testing that coefficient the discriminating statistic is $(d(2m)/m-d(2))/Q^2$.

### 2. Transverse transfer derived from the action

Take direction 3 as time, write $U_e,U'_e$ for spatial links at consecutive times, and $V_x$ for time links joining them. An oriented face for $e=(x,y)$ has Wilson weight $k(U_eV_y{U'_e}^{-1}V_x^{-1})$, where $k(h)=\exp(\beta\,\mathrm{tr}(h)/2)$. None of these faces belongs to the vortex. On a slice let
$$
 M_v(U)=\exp\!\left(\frac{\beta}{2}\sum_{p\ {\rm spatial}}\varepsilon_p\,\frac{\mathrm{tr}\,U_p}{2}\right).
$$
The marked $(1,2)$ faces occur at fixed $(x_1,x_2)$ for *every* value of time and of $x_4$. Thus $M_v$ is the same bounded, positive gauge-invariant multiplier on each slice. Splitting the spatial weight between its two neighbors, and integrating the time links once per interval, gives the kernel of $T_v=M_v K M_v$ with
$$
 K(U,U')=\int\prod_x dV_x\,\prod_{e=(x,y)} k(U_eV_y{U'_e}^{-1}V_x^{-1}).
$$
Haar invariance and centrality of $k$ identify $K=P C P$, where $P$ averages site gauge transformations and $C$ is the tensor product of one-link convolution operators by $k$. One can check positivity without any twist expansion. Expand $k$ in nonnegative powers of the fundamental character. Each power is a tensor-power character and decomposes with nonnegative integer multiplicities. Its convolution is positive semidefinite by character orthogonality. The expansion converges uniformly, so $C\ge0$ and $T_v\ge0$. For $\beta>0$ every spin occurs with a strictly positive coefficient, since it occurs in a tensor power.

The slice is a finite product of compact groups with full-support normalized Haar measure. The kernel is continuous, Hermitian and positive semidefinite. The compact positive-kernel trace formula gives finite trace equal to the integral of the diagonal. Equivalently, the one-link convolution eigenvalues are its character coefficients divided by the representation dimensions, with squared-dimension multiplicities. Their sum is $k(1)<\infty$ by the positive character expansion. Tensor products, the projection and bounded multipliers preserve trace class. Cyclic integration of $T_v^l$ gives the full partition function with the signs in the action, including $l=1$ by the diagonal formula. The integrand is strictly positive, so $Z^v>0$ and $T_v\ne0$. The same derivation works with time 4. At time one the two ends of the interval coincide, with the time link still integrated. At time two there are two distinct time intervals. Coincident spatial edges are used with their actual orientations, and parallel cells at length two are both counted. Dropping one of these cells would change the action.

`YMFormal.doubling_cost_sharp` (`formal/YMFormal/ShortSide.lean:49`) takes `Spectrum lam`, $1\le l$ and `doublingCost lam l ≤ 1/9`. The four `Spectrum` fields are top positivity, nonnegativity of every entry, domination by entry zero, and summability (`formal/YMFormal/Purity.lean:36`). List the eigenvalues with multiplicity, placing a maximum first and padding a finite list by zeros. Compactness, $T_v\ne0$, operator positivity and trace class supply the four fields. No simplicity hypothesis occurs. The sharp inequality applies to the **twisted** cost only after its own smallness has been shown. For the other ordering, $Z^v<Z$, take time in plane $(1,2)$ as in YM-R107b:39–52. The odd center-sector projection contains the straight winding fundamental character. It is gauge invariant, nonzero and odd. Strict positivity of convolution on every representation and the invertible spatial multiplier give a nonzero positive odd compression. Its positive power trace is $(Z-Z^v)/2>0$, including on the short periodic cells.

### 3. Where the four cost bounds come from

Write $m=2^k$, $n=8mt$, $N=2n=16mt$, $w=32m^2t$ and $r=R_k=100^{-m^2}/3$. Put $h_u(c)=\max(1,c/u-1)$. YM-R112:78–92 bounds $p_1(u,2u,A,B)$ by $h_u(A)h_u(B)\theta^{u/t}/40$ for all dyadic $A,B\ge2t$. In `ledger/evidence/YM-R112/SeedAllWidths.lean:343`, `seed_all_widths` takes $A=2^{c_3}t$, $B=2^{c_4}t$ with $c_3,c_4\ge1$, and $u=2^K t$. Its `wfac K c` is exactly one when $c\le K+1$ (line 284). In particular $c=K$ is legal for the present $K\ge3$. Both $(N,2N,N,b)$ and $(N,2N,a,N)$ are covered. This uses the version allowing the width to stop growing at its target. The formal hypotheses on $F$ include permutation symmetry and own-side cost monotonicity, which holds for ordinary positive trace powers by log convexity ($f(4l)-f(2l)\ge2[f(2l)-f(l)]$).

| Condition | Cost and permutation of the untwisted sides | Initial bound at first side $u$ | Number of same-side doublings |
|---|---|---|---:|
| C1 | $p_1(n,2n,a,b)$, $a,b\in\{w,2w\}$ | $(8m-1)^2\theta^{8m}/40$ | 0 |
| C2 | $p_3(N,2N,w,b)=p_1(w,2N,N,b)$, $b=w,2w$ | $u=N$, $h_N(N)=1$, $h_N(b)\le4m-1$, giving $e_2=(4m-1)\theta^{16m}/40$ | $k+1$ |
| C3 | $p_4(N,2N,a,w)=p_1(w,2N,a,N)$, $a=4w,8w$ | $u=N$, $h_N(N)=1$, $h_N(a)\le16m-1$, giving $e_3=(16m-1)\theta^{16m}/40$ | $k+1$ |
| C4 | $p_3(n,2n,w,b)=p_1(w,2n,n,b)$, $b=w,2w$ | $u=n$, $h_n(n)=1$, $h_n(b)\le8m-1$, giving $e_4=(8m-1)\theta^{8m}/40$ | $k+2$ |

These permutations exchange $1$ with $3$ or $4$ respectively. They act only on $F$. No permutation moving the vortex plane into another plane is used for $F^v$.

For C1 the bound at $m=1,\theta=1/2$ is $49/10240<1/200$. On doubling $m$ the ratio at this worst $\theta$ is at most $(15/7)^2 2^{-8m}<1$. For the other three bounds one can dispense with rounded logarithms. For $m\ge1$, $m\le2^m$. Hence $e_2\le e_3\le2^{-12m}$ and $e_4\le2^{-6m}$ at $\theta\le1/2$. Each is below $1/9$. With $\alpha=29/50$, $s$ doublings give $\alpha^{-1}(\alpha e)^{2^s}\le e^{2^s}$. Every intermediate bound stays at most the initial one because $\alpha e<1$. The final bounds are at most $2^{-24m^2}$ in all three cases, using $2^s=2m,2m,4m$ respectively. Since $2^{24}>9\cdot10000$, this is at most $r^2$. This also handles $\theta=0$. Only $0\le\theta\le1/2$ is meaningful since the nonnegative seed cost is bounded by $\kappa_0$. In YM-R118:95 the expression for $\log_2 R_k^2$ with two-decimal coefficients is approximate. The exact expression is $-2m^2\log_2 100-2\log_2 3$.

### 4. What the tube theorem supplies

All transverse sides in YM-R107b:62 are arbitrary positive integers. Its two projections are the **even and odd sectors for this one center flip**. The even trace sums over the other possible flux labels. Flux energy here compares the lowest energies of those two sectors. Further resolution of the other center labels would require additional information.

* **(B).** Write $a_e=A_e(n,2n)$, $b_e=A_e(2n,2n)$. Positivity of the compressed transfer gives $b_e\le a_e^2$, and $(b_0+b_1)/(a_0+a_1)^2=e^{-\kappa}$. Thus $2\rho\le y(1+\rho^2)$, $y=e^\kappa-1$. Since $0<\rho<1$, first $\rho\le y$, then $\rho\le(y/2)(1+y^2)$. Also $b_0/a_0^2\ge e^{-\kappa}(1+\rho)^2-\rho^2\ge e^{-\kappa}$ for $\kappa\le1/19$. This supplies $\kappa^{(0)}\le\kappa$ (YM-R107b:70–75).
* **(F).** In `ledger/evidence/YM-R107/TwoDirectionAt.lean:303` use the two sector log traces, parameter $\kappa/2\le1/38$, $v=\log(A_0/A_1)$ at the initial box, and $m=1$ in the source's notation. YM-R107b:54–58 gives $-\log\rho(2n,4n)\ge4[-\log\rho(n,2n)]-(68/25)\kappa$. The input floor is exactly the measured $\log(A_0/A_1)$. No odd-sector small-cost premise occurs.
* **Flux energy.** At half-period $l=L/2$, $A_1(l)\ge\lambda_1^l$ and $A_0(l)=\lambda_0^l(1+u_0)$, with $1+u_0\le e^{\kappa^{(0)}}\le e^\kappa$ at $m=0$. Subscripts on $\lambda$ denote sector maxima. Dividing gives $\rho\ge e^{-l\epsilon-\kappa}$, $\epsilon=\log(\lambda_0/\lambda_1)$ (YM-R107b:79).
* **(W).** YM-R107b:91–106 explicitly states the bound with the actual $\rho(B_m)$, including $m=0$. In the Hölder step (YM-R107:168–172) the two-charge kinetic operator is a gauge projection of $C\otimes1$, hence positive. Contracting the two spatial transporters with the fundamental and conjugate color indices inserts the normalized Wilson trace with factor $1/2$. Closing both static lines separately inserts $P(0)P(R)$ with factor $1/4$. The transporter multiplication operator has norm $\sqrt2$. The Schatten norms of the neutral and charged half-powers have exponents $2L/(L-T)$ and $2L/T$, yielding $\langle W\rangle\le(4\langle P(0)P(R)\rangle)^{T/L}$, also at $T=L$ by the operator norm endpoint.
* In the other time slicing, $P$ switches sectors and has norm at most one. Put $X=(1+u_0)\rho$. The two terms in the Polyakov correlation are bounded by $(1+u_0)e^{-R\epsilon}$ and $X e^{-(L/2-R)\epsilon}$, and $e^{-L\epsilon/2}\le X$. For $R\le L/2$ and $X<1$ this gives $\langle P(0)P(R)\rangle\le(2+u_0)(1+u_0)\rho^{2R/L}$. Four times this prefactor is at most $4(1+e^{1/19})e^{1/19}<9$. The numerical floor $c\ge3.57$ is used only to ensure $X<1$ in the actual-$\rho$ inequality. Here already $X\le e^{1/200}/300<1$. Substituting the source's generic $e^{-4^mc}$ for $\rho$ would discard the stronger input from the width induction.

At $\kappa=1/200$, $(y/2)(1+y^2)=0.002506323\ldots<1/300$ and $e^{68\kappa/25}=1.013692901\ldots<102/100$. Both expressions increase with $\kappa$. For $0\le\rho\le1/100$, integration of $2/(1-z^2)$ gives $\delta\le2\rho/(1-10^{-4})<2.01\rho$ for $\rho>0$, with equality at zero in the non-strict bound. Conversely $\rho\le\delta/2$ everywhere. Thus the three constants and the local premise in (W) all apply.

### 5. The scale induction and its formal statement

The base is $\rho\le1/300=R_0$ from C1 and (B). Suppose $\rho\le r$ on the old four width pairs. With those widths fixed, (F) doubles **each plane direction once**, from $(n,2n)$ to $(N,2N)$. The new $\rho$ is at most $1.02r^4<0.01$, so $\delta\le D=2.0502r^4$. At $(N,2N,w,b)$, C2 bounds the cost and the plane step already bounds $\delta(N,2N,2w,b)$. Use Lemma 1 with $Q=r^2+D$ to reach $a=4w,8w$, giving $\delta\le H=4(D+0.3Q^2)$. At $(N,2N,a,w)$, C3 bounds the cost and the preceding step at $(a,2w)$ gives the other input. With $Q'=r^2+H$, the bound on $\delta$ on the four target pairs is
$$
 E=4(H+0.3Q'^2)=16D+4.8Q^2+1.2Q'^2 .
$$
Writing $x=r^2\le1/90000$, $D\le x/40000$, $Q\le1.000025x$, and $Q'\le x+4(2.0502+0.3\cdot1.000025^2)x^2<1.001x$. Both inputs meet $1/9$. Then $E\le(32.8032+4.8\cdot1.000025^2+1.2\cdot1.001^2)r^4<38.9r^4$. Therefore $\rho\le E/2<19.5r^4<27r^4=R_{k+1}$. The target widths are $w_{k+1}=4w$ and $2w_{k+1}=8w$.

| `ledger/evidence/YM-R118/WideTori.lean` | Statement read from the source |
|---|---|
| `Tr`, lines 57–59 | For every natural length $l$, the cost $2g(l)-g(2l)$ is nonnegative and, if at most $1/9$, its successor is at most $29/50$ times its square. This is a pair of inequalities. |
| `Hyp`, lines 137–149 | `le` orders $F^v\le F$. `f3,f4` require untwisted transverse cost nonnegativity. `v3,v4` require `Tr` for each twisted transverse slice. `rho_nonneg,rho_le,le_rho` impose $0\le\rho\le\delta/2$ and $\delta\le2.01\rho$ at $\rho\le0.01$. `base,plane` impose the two consequences in (2) whenever the initial $p_1(n,2n,c,d)\le1/200$. No general trace representation, side symmetry, C1–C4, or seed is a field. |
| `transverse_growth`, lines 80–84 | Given `Tr g`, nonnegative costs of $f$, $g\le f$, and $u_0+d_1\le Q\le1/9$, bound $d(2^{i+1}l)$ by $2^i(d(2l)+0.3Q^2)$ for every natural $i$. Its $i=0$ is the paper's $i=1$. |
| `two_step`, lines 171–179 | At a fixed plane $(N,M)$, requires $\delta(2w,2^j w)\le D$ and $p_3(w,2^j w)\le\pi$ for $j\le1$, and $p_4(2^{i+1}w,w)\le\pi'$ for $1\le i\le2$. Requires $\pi+D\le1/9$ and $\pi'+4(D+0.3(\pi+D)^2)\le1/9$. Gives $E$ with these two upper bounds replacing $Q,Q'$ at $(2^{i+1}w,2^{j+1}w)$ for $1\le i\le2$, **$0\le j\le2$**. The second width can also be $2w$. The caller needs $4w,8w$. The proof uses the first two input families only at $j=1$. |
| `closing`, lines 255–258 | For $0\le x\le1/90000$ and the three specified equalities for $D,Q,Q'$, proves both eligibility conditions and $E/2\le27x^2$. The sharper paper number 19.5 is unnecessary for this statement. |
| `wide_induction`, lines 288–297 | Any natural-valued sequences with $n_{k+1}=2n_k$, $w_{k+1}=4w_k$ and hypotheses C1–C3 as above. Conclusion for every $k$ and $i,j\le1$ is $\rho(n_k,2n_k,2^iw_k,2^jw_k)\le R_k$. At the new plane, C2 tests the undoubled third width $w_k$, C3 the undoubled fourth width $w_k$ with third width $2^{i+1}w_k$ ($i=1,2$). Lines 354–359 use $i+1,j+1$ in `two_step` to rewrite the new widths in terms of the old ones. |

For the extension by zero, the predicate “has a zero side” is invariant under doubling any coordinate. Thus `le`, `f3` and `f4` on these boxes reduce to $0\le0$. In `v3` and `v4`, a zero spectator makes the entire one-variable function zero. With positive spectators, at $l=0$ the current and successor costs are zero, and at $l>0$ both involve only positive boxes. This gives both `Tr` fields. For `rho_nonneg` and `rho_le` the two sides are zero, and `le_rho` has conclusion $0\le2.01\cdot0$. In `base` a zero among $n,c,d$ gives $0\le1/300$. In `plane` the same zero persists at the next plane, giving $0\le1.02\cdot0^4$. The physical seed uses $t\ge1$. No trace of the zeroth power on an infinite-dimensional Hilbert space has been assumed.

The recomputed SHA-256 is `abf129890e1fc022d49b3c1daa6e6f645ca7f1ef5749b2fb0b9cfbd08415d09c`. It equals the transcript digest. The four final `#print axioms` names occur in the same order, with `propext`, `Classical.choice` and `Quot.sound` for each in the Lean 4.35.0 transcript. All the physical inputs to `Hyp` are accounted for above. The physical identification, C1–C4, (W), the thermodynamic argument, the wider-width extension below and Proposition 5 are outside this file.

### 6. Flux, Wilson loops and local limits

The half-period box has plane area $2n^2=128\,4^kt^2$. Thus Theorem 2 gives $-\log\rho\ge\log3+(\log100)(2n^2)/(128t^2)$. The vortex deficit is $2\rho/(1+\rho)\in(0,2r]$. With $L=2n$, the energy inequality gives $n\epsilon(L)\ge4^k\log100+\log3-\kappa\ge4^k\log100$. Since $4^k/n=L/(128t^2)$, $\epsilon(L)/L\ge(\log100)/(128t^2)$. For the loop measure the plane is **square**, $L\times L$. The power in (W) gives $4^k\,2RT/L^2=RT/(128t^2)$, leaving the prefactor $9^{T/L}$. Numerically $\log(100)/128=0.035977892\ldots>1/28=0.035714285\ldots$. This proves the stated upper bound throughout $1\le T\le L$, $1\le R\le L/2$. It is a lower bound on an area decay rate. No limit defining a tension, matching loop lower bound, or upper bound on tension is required.

For each fixed lattice rectangle the restrictions hold eventually, and $9^{T/L}\to1$. If $T$ grows with $L$ the prefactor need not tend to one. For local limits, extend the finite periodic fields periodically to the countable edge set of $\mathbb Z^4$. Its configuration space is compact metrizable, so probability measures have weakly convergent subsequences. Each normalized fundamental loop is a bounded continuous cylinder function. Every weak limit along this sequence therefore inherits the inequality, simultaneously for the countably many rectangles and translates. If “all local observables” includes bounded measurable functions, for a fixed finite edge set the conditional density relative to Haar is bounded by $\exp(2\beta N_p)$ where $N_p$ counts incident plaquettes. The same bound passes to local marginals of a weak limit. Continuous approximation in Haar $L^1$ then gives convergence for each bounded measurable cylinder along the same subsequence.

The smallest period diverges. Any fixed neighborhood eventually embeds with its finite interaction boundary intact, and the boundary-to-volume ratio is $O(\sum_j1/L_j)\to0$. Unbounded aspect ratios cause no obstruction. Translation invariance passes to the limit. For the finite-range Wilson action, the conditional expectation in a fixed window of a continuous local observable depends continuously on the finitely many boundary links. Test that conditional integration identity against continuous exterior cylinder functions. For large periods these finitely many variables embed without wraparound identifications, so the identity holds in each torus expectation and passes to the limit. This yields the infinite-lattice Gibbs identity by cylinder approximation. The limsup itself needs only compactness and continuity of the loop.

Corollary 4 applies to all limit points of the **specified sequence**, without identifying the limits of permuted anisotropic sequences. At spacing $a_{\rm lat}$, $t a_{\rm lat}=\ell_s$ converts the bound to $1/(28\ell_s^2)$ in physical units, conditional on the seed along that trajectory. No continuum Wilson-loop limit is constructed. For the November condition, `formal/YMFormal/CollisionSeed.lean:175` (`short_seed_after_five`) sends the all-axis $1/45$ seed at $t$ to $1/80$ at $32t$, using the two trace estimates of that file. Axis permutation supplies the all-axis premise for a periodic cube-type seed. Algebraically $44\kappa(32t)\le(44/45)^{32}<44/80$. Consequently the qualitative title also follows at fixed coupling from that seed, with guaranteed exponent $1/[28(32t)^2]$. The quoted $1/(28t^2)$ uses $1/80$ at $t$.

### 7. Proposition 5, including the missing tail estimate

At the fixed plane write $G=F^v$, $q_i=2G-G\circ D_i$, suppress the plane coordinates, and put $d=2\operatorname{artanh}r\le2.01r$, $Q=p_3(w,2w)+\delta(2w,2w)$. By C4, $Q\le r^2+d\le2.02r<1/19$. The exact commutation identity is
$$
 q_3(D_4y)=2q_3(y)-2q_4(y)+q_4(D_3y).
$$
Dropping the nonpositive middle term gives the required upper bound. The stack is invariant under transverse interchange. From identity (1), $c(w)=q_3(w,2w)\le Q$.

Set $\alpha=29/50$ and $C=12/5$. At $y=(a,2a)$, if $c=c(a)\le1/19$, symmetry of $(2a,2a)$ and the first sharp estimate give $q_4(2a,2a)=q_3(2a,2a)\le\alpha c^2$. Then $q_3(a,4a)\le2c+\alpha c^2\le(2+\alpha/19)/19<1/9$. A **second** eligible sharp estimate yields
$$
 c(2a)\le\alpha(2c+\alpha c^2)^2\le\alpha(2+\alpha/19)^2 c^2<Cc^2 .
$$
Read the last inequality non-strictly at $c=0$. In particular $c_j=c(2^jw)\le Q$ for all $j$, $c_1\le2.4Q^2$, $c_2\le13.824Q^4$, and $c_j\le Q(CQ)^j$ since $CQ<1$. At $a=2^jw$, $j\ge1$, $s(a)=q_3(a,a)\le\alpha c_{j-1}^2$ by an eligible own-side doubling.

Twice using $\delta(D_iy)\le2\delta(y)+q_i(y)$ gives $\delta(2a,2a)\le4\delta(a,a)+2s(a)+c(a)$. For squares starting at $2w$, divide the recurrence by successive powers of four. The total normalized error is bounded by
$$
 \sum_{m\ge0}4^{-m-1}\big[2s(2^{m+1}w)+c_{m+1}\big]
 \ \le\ \frac{(2\alpha+C)Q^2}{4}
       \sum_{m\ge0}\left(\frac{(CQ)^2}{4}\right)^m
 \ \le\ \frac{0.89}{1-(2.4/19)^2/4}\,Q^2<0.9Q^2 .
$$
At $Q=0$ the non-strict $0.9Q^2$ bound is immediate. Saying the first summand dominates does not by itself bound this positive tail. The display supplies the missing estimate and proves $\delta(a,a)\le[a^2/(4w^2)](d+0.9Q^2)$.

For $b=2^m a\ge a\ge2w$, the starting cost $q_4(a,a)=s(a)\le\alpha Q^2<1/9$. Further doublings of this same side preserve smallness and give $q_4(a,2^h a)\le s(a)$. The normalized error in the linear recurrence is at most $s(a)\sum_{h=0}^{m-1}2^{-h-1}\le s(a)$. Therefore
$$
 \delta(a,b)\le (b/a)[\delta(a,a)+s(a)]
 \le \frac{ab}{4w^2}(d+1.5Q^2),
$$
since $4w^2/a^2\le1$ and $0.9+0.58<1.5$. The square case is already covered. Now $Q^2\le4.1r^2\le0.014r$, so the last bracket is at most $2.031r\le2.04r$. Transverse interchange covers $a>b$. The proof in fact gives $0.51(ab/w^2)r$. Finally $1-e^{-\delta}\le\delta$ converts the displayed proposition to the logarithmic inequality in Result 5. No global cost monotonicity is needed in this proof beyond the local consequence of the sharp inequality. The separate input $(\star)$ in C4 has its own proof of monotonicity for ordinary traces.

The unused square-limit observation in YM-R118:163 also follows: the positive increments of $\delta(a,a)/a^2$ on dyadic squares are bounded by a summable sequence by the same square recurrence, and the sequence is nonnegative. Subtract the accumulated positive increments to obtain a bounded-below decreasing sequence. Thus the limit exists and inherits the stated $0.51r/w^2$ upper bound.

### 8. Repair to Result 6 and the width threshold (reviewer question 4)

There is a stronger induction with the **same** $n_k,w_k,R_k$ and constants. Let
$$
 I_k=\{2^j t:1\le j\le2k+6\},\qquad J_k=\{4w_k,8w_k\}.
$$
Then $I_{k+1}=I_k\cup J_k$. Claim $\rho(n_k,2n_k,a,b)\le R_k$ for every $(a,b)\in I_k^2$.

1. C1 still holds on $I_k^2$, since $h_n$ is nondecreasing in its argument. This proves the base at $k=0$ even for widths $2t$ and $4t$. At a general scale it allows the plane step on **all** of $I_k^2$, giving $\delta\le D$ there at the new plane.
2. For every $b\in I_k$, $h_N(b)\le4m-1$, including $b<N$, where the factor is one. The C2 proof bounds $p_3(N,2N,w,b)$ by $r^2$. Both $(w,b)$ and $(2w,b)$ are in the old grid. Lemma 1 gives $\delta\le H$ on $J_k\times I_k$. Since $H\ge D$, this bound holds on $I_{k+1}\times I_k$.
3. For every $a\in I_{k+1}$, $h_N(a)\le16m-1$. The C3 proof now bounds $p_4(N,2N,a,w)$ by $r^2$. The input at $(a,2w)$ is already at most $H$, whether $a$ was old or new. Lemma 1 gives $\delta\le E$ at all of $I_{k+1}\times J_k$. Since $E\ge H$, every target pair is covered, and $E/2\le R_{k+1}$ closes the induction.

The monotone factors in the explicit upper bound justify both comparisons even when the actual spectator-width dependence is unknown. A separate check for **equal** widths is to take the first scale at which a dyadic target is an old width ($w_j$ or $2w_j$, or in $I_0$ for small targets), then keep it fixed. At each subsequent scale C1 holds and $1.02 R_j^4\le R_{j+1}$. This gives the diagonal conclusion without the mixed-width induction. The index checker `widths.rs` visited 59,620 plane inputs and 5,148 newly added pairs over $k=0,\ldots,32$, checking the parents and C1–C4 at the worst $\theta$.

In particular $L=2n_k\in I_k$, so (W) holds in the measure on $L^4$. This finite-volume measure is invariant under permutations of the four axes. Thus **every limit point of these periodic cubes satisfies the bound in all six orientations in the same state**, without phase uniqueness. The original anisotropic corollary also stands. The review gives no identification between the cubic state and an anisotropic limit point.

For the $(n_k,2n_k)$ plane the remaining mixed case, one width above $2w$ and one below, is also accessible. Fix $a\in I_k$ and apply Lemma 1 to $(n,2n,a,w)$ in direction 4. The symmetric version of C4 gives $p_4\le r^2$ by $h_n(a)\le8m-1$. At $(a,2w)$ the enlarged induction gives $\delta\le d$. For dyadic $b\ge2w$,
$$
 \delta(n,2n,a,b)\le\frac b{2w}\,[d+0.3(r^2+d)^2].
$$
Together with Proposition 5 this covers all dyadic $a,b\ge2t$ on these planes, with at most linear growth in each width beyond the grid. The **original wording** of O1 (YM-R107b:126) asks for a pointwise comparison of the *difference* of two costs to $\delta$. The present derivation bypasses that comparison. It does not establish it, or a theorem for completely arbitrary plane aspect ratios. R118:29–30, 121 and 171 should distinguish the width needed for an **active transverse doubling** from a width already reached that can be held fixed.

### 9. Independent finite gauge computations

**Method.** In $\mathbb Z_2$ expand each plaquette weight as $\cosh\beta(1+U_p\tanh\beta)$. The normalized link sum kills every selection of faces whose boundary is nonzero modulo two. `surfaces.rs` forms the full edge-by-face boundary matrix of the periodic cell complex, eliminates it over $\mathbb F_2$, and enumerates the kernel in Gray order. It counts surfaces by integer area and intersection parity with the entire marked stack. If $S_0,S_1$ are the resulting even and odd polynomials at $\tanh\beta$, then
$$
 Z=(\cosh\beta)^{\#p}(S_0+S_1),\quad
 Z^v=(\cosh\beta)^{\#p}(S_0-S_1),\quad
 \rho=S_1/S_0,\quad \delta=2\operatorname{artanh}\rho .
$$
The volume factor cancels in each doubling cost. The odd sum is evaluated directly, which resolves flux ratios far below the precision of subtracting two bulk log traces. The coefficients are exact integers. The reported functions of $\beta$ use binary64.

For the larger three-dimensional plane test ($2\times4\times2$ to $4\times8\times2$), the program independently contracts the dual Ising spin sum along direction **2**. A closed surface is specified by domain walls of dual spins and any of the eight bond boundary conditions. The two global spin flips give the same walls. The boundary condition around direction 3 is the stack-intersection parity. Each inter-row transform is the tensor product of the bond matrices with diagonal 1 and off-diagonal $\tanh\beta$. Summing the two possible closures along direction 2 gives periodic and antiperiodic sectors there. On the initial box both $\log(S_0+S_1)$ and $\rho$ agree with direct surface enumeration. In addition, for $2^3$ and $3\times3\times2$ the direct dual enumeration and the primal elimination give identical **integer histograms**, before evaluating a coupling.

**Archived $\delta$ values.** The box in this table has third length $2l$ in the notation of `transverse_z2.txt`.

| Box | $\beta$ | Independent $\delta$ | Archived $\delta$ |
|---|---:|---:|---:|
| $2\times2\times2$ | .10 | $3.953468463717\,10^{-4}$ | $3.953468\,10^{-4}$ |
| $2\times2\times4$ | .10 | $7.903575797054\,10^{-4}$ | $7.903576\,10^{-4}$ |
| $2\times2\times4$ | .20 | $1.235783021274\,10^{-2}$ | $1.235783\,10^{-2}$ |
| $2\times3\times2$ | .10 | $3.930468201772\,10^{-6}$ | $3.930468\,10^{-6}$ |
| $2\times4\times2$ | .10 | $3.910738968751\,10^{-8}$ | $3.910739\,10^{-8}$ |
| $3\times3\times2$ | .10 | **$3.889127138866\,10^{-9}$** | **$3.889161\,10^{-9}$** |
| $2\times3\times4$ | .30 | $5.598288699839\,10^{-3}$ | $5.598289\,10^{-3}$ |

Six round to the archived mantissas. The seventh differs by $3.39\,10^{-14}$ absolutely, about $8.71\,10^{-6}$ relatively. This signal is sensitive to subtracting two numerical log traces, as done in the original program. Use the direct odd/even result or report fewer significant digits there. Replaying the original diagonalization reproduces the archived digits exactly.

**Brute force.** On $2^3$ at $\beta=0.1$ the program also enumerated **all $2^{24}=16,777,216$ link assignments**, without fixing gauge. It obtained $\log Z=0.1204013575851$, $\log Z^v=0.1200060107387$, and $\delta=0.0003953468463713$. On $1\times2\times2\times1$ at $\beta=0.14$ all $2^{16}=65,536$ assignments gave $0.9200958587217$, $0.8371678414906$ and $0.08292801723115$ respectively. Both absolute log partitions agree with the surface sum including its $\cosh$ factor within $10^{-13}$. This checks the signed action and periodic incidences independently of either transfer construction.

**Second group.** For $\mathbb Z_4$ with weight $\exp(\beta\cos(\pi U_p/2))$, the normalized character coefficients are $(1,t,t^2,t)$ with $t=\tanh(\beta/2)$. A shift by the order-two element gives sign $(-1)^q$ on character $q$. In three dimensions `clock4.rs` sums the dual clock gradients including each of the $4^3$ periods, fixing one spin to remove the global fourfold multiplicity. The third period modulo two gives the parity of the surface. Direct enumeration of all $4^6$ link assignments on $1\times2\times1$ agreed with the dual $\delta$ within $10^{-12}$ at all three couplings.

**Growth away from the archived cases.** Ratios are for the full Lemma 1 bound. The input box is the undoubled box. In particular $i=2$ tests the first informative doubling. Direction 3 is varied in four dimensions as well.

| Group | Input box | $\beta$ | $Q$ | $i$ | LHS/RHS |
|---|---|---:|---:|---:|---:|
| $\mathbb Z_2$ | $2,2,1$ | .075 | .04568769 | 2 | .167132 |
| $\mathbb Z_2$ | $1,2,1$ | .020 | .08079947 | 2, 3 | .449590, .449590 |
| $\mathbb Z_2$ | $2,3,1$ | .125 | .10599592 | 2 | .004388 |
| $\mathbb Z_2$ | $1,2,2$ | .070 | .05930966 | 2 | .973815 |
| $\mathbb Z_2$ | $1,2,1,1$ | .012 | .09571165 | 2 | .173293 |
| $\mathbb Z_4$ | $1,2,1$ | .005, .010, .020 | .020025, .040100, .080400 | 2 | .293600, .293085, .292062 |

For example the four-dimensional starting box at $\beta=.014$ has $Q=.11160736$, just *above* $1/9$ and excluded from the test. Among the eligible gauge cases the highest measured ratio was $0.973815309$.

**Plane step away from the archived cases.** Each ratio uses the actual right side of (B) or (F). The receipt includes the inputs and outputs for all cases, including ineligible controls.

| Group | Input box | $\beta$ | $\kappa$ | $\rho$ after the plane step | (B) ratio | (F) ratio |
|---|---|---:|---:|---:|---:|---:|
| $\mathbb Z_2$ | $1,2,2$ | .020 | .00320298 | $5.11457\,10^{-14}$ | .499394 | .123128 |
| $\mathbb Z_2$ | $1,2,3$ | .055 | .01896375 | $2.49249\,10^{-10}$ | .952079 | .034263 |
| $\mathbb Z_2$ | $2,4,2$ | .120 | .00163187 | $5.94413\,10^{-30}$ | .000102 | .121938 |
| $\mathbb Z_2$ | $2,4,2$ | .200 | .01238487 | $6.23392\,10^{-23}$ | .000789 | .103176 |
| $\mathbb Z_2$ | $1,2,1,1$ | .005 | .03984998 | $3.90599\,10^{-19}$ | .001228 | .897276 |
| $\mathbb Z_2$ | $1,2,1,1$ | .0005 | .00399850 | $3.90625\,10^{-27}$ | .000125 | .989183 |
| $\mathbb Z_4$ | $1,2,1$ | .005 | .01997500 | $3.05171\,10^{-21}$ | .001239 | .118390 |
| $\mathbb Z_4$ | $1,2,1$ | .010 | .03989998 | $7.81198\,10^{-19}$ | .002452 | .112144 |

At $\beta=.020$ its plane cost exceeds $1/19$. No eligible growth or plane inequality failed in either group. Four-dimensional checks here include short periodic cells. These finite sums do not test the $SU(2)$ seed.

### 10. Reviewer questions and disposition

For question 1 the same transverse transfer works at every positive period. For question 2 each use of Lemma 1 has its doubled-box input in hand. For question 3 both the stated and formal width estimates include the short-side case. Question 4 has the stronger answer in Section 8.

**Question 5 and priority.** From the finite-volume inequality the local-limit corollary follows immediately. The nontrivial implication is from one periodic purity estimate to a volume-uniform area exponent. A volume-uniform gap in the usual eigenvalue-ratio sense controls the largest excited eigenvalue. The cost also involves the sum of all excited weights. For instance a top eigenvalue 1 with $M_n=\lceil e^{2\gamma n}\rceil$ levels at $e^{-\gamma}$ has gap $\gamma$ at every volume, yet $2\log(1+M_ne^{-\gamma n})-\log(1+M_ne^{-2\gamma n})$ grows like $2\gamma n$. This example distinguishes spectral hypotheses. It is an abstract spectrum and does not decide an implication employing the locality and symmetries of the Wilson theory.

A literature search should identify which results start from a periodic spectral gap or from a normalized excited trace on one box, then check the required boundary uniformity, center symmetry and flux sector. Look for finite-size confinement criteria, two-direction electric-flux recursions, vortex-free-energy to Wilson-loop inequalities of Tomboulis–Yaffe type, and the boundary hypotheses in Chatterjee's confinement theorem. Local source pointers are `notes/YM-O08-literature-review.md:5`, `notes/mass-gap-reading-and-topology.md:13` and `tasks/YM-R07.md:8`. A theorem starting from a vortex **area exponent** supplies a final implication. It would still need an identification of its hypothesis with the single periodic seed. Published priority and any direct published implication from a mere periodic spectral gap remain undecided in this review.

| Part of the Result | Disposition |
|---|---|
| Title | Supported as a conditional upper bound for normalized fundamental rectangular Wilson loops in the stated coordinate planes. |
| 1 | Supported at the stated cutoff, with the spectral improvement and the distinct abstract cutoff in Section 1. |
| 2 | Supported on all four stated width pairs and, by the paper extension, throughout $I_k^2$. |
| 3 | All three finite-volume consequences supported, with the half-period box for the flux and a full square plane for loops. |
| 4 | Supported for each fixed rectangle and each limit point of the specified sequence. The physical-units statement is conditional on a trajectory satisfying the seed. |
| 5 | Supported with the explicit positive-tail summation in Section 7. |
| 6 | Revise the asserted obstruction on narrower tori and the statement about comparable sides. Cubic periodic limits give all orientations together. General uniqueness, the pointwise cost-difference form of O1, and tension upper bounds remain open here. |

## Not done / not checked

No fresh Lean build, end-to-end Wilson formalization, examination of the full `native_costs` implementation, independent proof of the seed, or continuum construction was undertaken. No online literature search or originality claim was made. The new width and optimal-cutoff arguments have paper proofs and finite checks. No kernel replay or human review of these extensions is claimed. The finite gauge tests cover $\mathbb Z_2$ and $\mathbb Z_4$. Four-dimensional $SU(2)$ dynamics remains outside these computations.
