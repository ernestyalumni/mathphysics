# YM-N36bcr. Independent paper review of the corrected centered pencil

**Reviewed:** N36bc at 1b2f5bdb9 and N36br Opus at c1a3dfc0b. **Verdict: accept the conditional paper argument in the actual N36b setting, with the stated precision amendments below.** The numerical output and interval realization have not been rerun or independently reduced here. Cross-family review of the mathematical implication is separate from cross-family reproduction of the arithmetic.

## 1. The true and reciprocal pencils

I checked the corrected N36b registration Sections 1, 2 and 5, N35C (6)–(7), N36b (1), and the original and corrected assembler at the reviewed pin. Write (v=h f), where (f) is the eight-dimensional independent feature vector, (h>0) is the spatial multiplier, and (S=int v v^{mathsf T}). For an actual pin (b), write (phi=f(b)), (c_l=A_lphi), (g_l=f^{mathsf T}c_l), and (Z_b=h(b)^2phi^{mathsf T}A_Pphi>0). Then the primed matrices are

[
 G'=int rac{g_{P-t}}{g_t}v v^{mathsf T},qquad
 J'_j=int rac{g_{t-j}}{g_{P-t+j}}v v^{mathsf T},qquad
 B'_j=A_jJ'_jA_j .
]

The N35C matrices scale as (G_b=G'/Z_b) and (B_{j,b}=Z_b B'_j). Therefore both terms of the unprimed exact pencil scale by the same factor (1/Z_b). One must omit the erroneous extra (z=phi^{mathsf T}A_Pphi) in (B'_j); the corrected code does. Positivity of (G') follows from independent features and positive densities. The registered time indices have strictly positive powers, including (t-j).

The exact constant identity also follows without reciprocal integration:
[
 w=G'c_t=S c_{P-t},qquad
 B'_j w=A_jJ'_j c_{P-t+j}=A_jS c_{t-j}=c_t .
]
Here (A_j S A_l=A_{j+l}). Equivalently, the original feature coefficient (c_F=h(b)c_t) gives the same hyperplane because the extra positive scalar cancels. Thus for (B'=(1+q_0)B'_1-B'_2) one has (B'w=q_0c_t). It is an exact consequence of Markov normalization and the correct transfer powers. A numerical check of this column alone would admit a swap of the two ancestors, as the same-family review found. The corrected order (B'_1,B'_2) is used in the actual assembler.

With a positive pointwise numerator and a relative reciprocal residual (delta<1), integration of the squared feature test gives the positive matrix inequalities
((1-delta_G)G'preceqwidehat G'preceq(1+delta_G)G') and the analogous inequalities for the two (B'_j). In particular (B'preceqoverline B') for the inflated first ancestor and deflated second ancestor in N36b (1); their order is essential. These are statements about exact polynomial reciprocal contractions, followed by entrywise interval enclosures, rather than about choosing arbitrary matrices independently from the enclosing intervals.

## 2. Lemma H, including zero cost

Suppress primes to state the linear algebra. Assume (G>0), (c_F
e0), (0le d<1), the relative Gram inequalities, (Bpreceqoverline B), and (BGc_F=q_0c_F), with (q_0ge0), (etage0) and (q'=q_0+eta). These conditions hold in N36b's registered setting, where (0<q_0<1). Put (w=Gc_F). Suppose
[
 q'(1-d)c^{mathsf T}widehat G c
    -c^{mathsf T}widehat Goverline Bwidehat Gcge0
 quad(c^{mathsf T}w=0).
]

For an actual centered coefficient (c_0), put (u_0=Gc_0), so (u_0^{mathsf T}c_F=0). Take
[
 s=rac{w^{mathsf T}widehat G^{-1}u_0}
          {w^{mathsf T}widehat G^{-1}w},
 qquad u=u_0-sw,qquad c=widehat G^{-1}u .
]
This is the metric projection of (u_0) onto (w^perp) in the dual metric, in the sense that (w^{mathsf T}widehat G^{-1}u=0). In particular the tested (c) is in the author's hyperplane. Applying the premise, the minimizing property of (s), and inverse order gives
[
 u^{mathsf T}Bule u^{mathsf T}overline B u
 le q'(1-d)u^{mathsf T}widehat G^{-1}u
 le q'(1-d)u_0^{mathsf T}widehat G^{-1}u_0
 le q' u_0^{mathsf T}G^{-1}u_0.
]
The exact column identity and centering cancel the cross term:
[
 u^{mathsf T}Bu=u_0^{mathsf T}Bu_0+
                  s^2 q_0 c_F^{mathsf T}G c_F
 ge u_0^{mathsf T}Bu_0 .
]
This independently proves Lemma H with no defect inflation, including (eta=0). The code's interval basis (e_i-(w_i/w_k)e_k) spans the true required hyperplane whenever the interval for (w_k) excludes zero. Enclosing its congruence matrix and padding with the unit entry is sound.

**Precision amendment to the abstract statement.** N36br lines 80–94 should explicitly include (G>0,c_F
e0,q_0ge0) (and specify (0le d<1)). The last sign above does require (q_0ge0); (q'ge0) alone is insufficient. An elementary counterexample to the overly general statement is (G=I_2,c_F=e_1,widehat G=egin{pmatrix}1&1/2\1/2&1end{pmatrix},d=1/2,q_0=-1,eta=1,B=overline B=operatorname{diag}(-1,1/8)). The tested form on (c=(0,c_2)) is (c_2^2/8ge0) because (q'=0), yet the asserted centered form bound gives (1/8le0). These omitted conditions are already supplied by N35C/N36b in the application, so this precision amendment does not weaken a registered conclusion.

## 3. The separate C8 cover at eta = 0

The Opus R6 reader at c1a3dfc0b, functions `pencil`, `certify` and `r6` in `ym_n36br_review.rs`, uses the other exact valid hyperplane, (c^{mathsf T}widehat Gc_F=0). In that case set (u=widehat Gc). Then (u^{mathsf T}c_F=0) already, and
[
 u^{mathsf T}Bule q'(1-d)u^{mathsf T}widehat G^{-1}u
                    le q' u^{mathsf T}G^{-1}u
]
directly. There is no metric-projection loss in this formulation either. The code's choice `imv(&x.g,&x.ct)` is the required interval enclosure. Its Neumann reciprocal (sum_{k=0}^{n-1}[-(g-x_0)/x_0]^k/x_0) has relative residual at most ((r/x_0)^n) on a certified range with radius bound (r), and the reader rejects residual bounds at least (1/2).

A completed dyadic box cover of ([-2,2]^7) indeed gives an all-pin bound if the stated interval enclosures are valid. Actual pins have positive numerator functions; an unphysical feature combination in a box does not need a positive law of its own. A positive denominator range and a certified congruence over the entire box include every actual pin therein. The two closed children cover a parent, and the reported completion condition is an exhausted queue, not the fraction of the box certified. Failed boxes do not imply failed actual pins.

The original author's corrected note explicitly keeps the (eta) target at the rounded machine value corresponding to (q_0/10). C8's stronger zero-defect cover is a separately reported same-family reproduction using a different reader, with the smaller (q_0) cases at (eta=1/2) unresolved. The algebraic justification of the strengthened method is accepted by this cross-family paper review. The numerical completion at the cited couplings, orders and periods still awaits the requested independent replay, which I did not run. Do not change the scope of the original author's committed cover based on this review.

## 4. From centered comparison to bounded predictions and the original ring

The feature span contains the constant. For the polynomial transfer, both (K_j) vanish on its orthogonal complement. They are self-adjoint, preserve constants and thus preserve centered functions. Because (q'ge0), the centered estimate extends from the finite feature span to all centered (L^2(
u_b)) functions by orthogonal decomposition. Consequently, for a bounded terminal function with any mean,
[
 D_2-(1+q_0)D_1
   =langle f,(M-q_0I)fangle
   leeta,operatorname{Var}_{
u_b}(f)
   leeta|f|_infty^2 .
]
This also permits bounded tests depending on the early pin. A uniform certified pin defect can be integrated with the true polynomial ring's pin law. For mean defects use that same law.

The original Wilson path law remains a different positive normalized joint law. N35C (3)–(4) bounds its Hellinger distance to the polynomial ring by the whole-period error (Hle c^{-P/2}-1) in the stated convention, where (P) counts elementary steps and (c) is the pointwise elementary kernel comparison factor. The N35 (9) comparison at (q_0<q<1) must still pay
[
 rac{1+q}{q-q_0}
 left[(2+2sqrt{1+q_0})H+sqrt{delta_0}ight]^2
 |f|_infty^2 .
]
Even (delta_0=0) from a zero-defect polynomial cover leaves the Hellinger term. This is why this centered pencil or its all-pin cover does not establish the ordinary Wilson sign at the same parameters or anything about cutoff-uniform physical scales.

## 5. Remaining generic interval guard

The amended `recip_poly`, interval multiplication and positive-definiteness guards address the three cited C6 code paths. A remaining generic issue is that the fused multiply-add division residual in `ym_n36b_common.rs` lines 317–327, and its use in point division or reciprocal at lines 387–398, does not have the multiplication underflow guard. For example let (a=2^{-1074}), the least positive binary64, and (b=3/2). The round-to-nearest quotient is (q=a); the exact residual (a-qb=-a/2) rounds to signed zero. The sign-only `div_lo` then returns (a), larger than the exact quotient (2a/3). This is a paper counterexample for generic interval inputs, not evidence that a registered case reaches it.

Before extending to very small scales or more features, make point division and reciprocal round outward even when the computed residual is zero, or explicitly verify a sufficient no-underflow residual condition. Also reject nonfinite endpoints before interval extrema. The Opus independent interval multiplication/division steps outward unconditionally and so does not have this particular residual-sign issue. Its completion still requires finite valid intermediate operands. I did not determine the minimum division residual for the committed numerical fixtures; the prior report's minimum nonzero multiplication does not alone establish that property.

C10's monotonicity is correct for the true pencil after subtracting (qI), and the binary (q_0) interpretation is appropriate. For the original (q_0/10) target use the actual machine defect passed to the test (or round conservatively for the desired exact ratio). The (eta=0) case has no such representation issue.

**Disposition.** Accept the centered-pencil paper implication for the registered positive (q_0) values. Accept the conditional all-pin implication of the C8 method, pending independent numerical reproduction for its completion claim. Add the explicit hypotheses to Lemma H and harden generic division for later packets. Neither a Wilson Hellinger bound nor a physical-limit certificate is supplied by this review. No numerical data, GPU, CPU measurement, or independent reduction was run.
