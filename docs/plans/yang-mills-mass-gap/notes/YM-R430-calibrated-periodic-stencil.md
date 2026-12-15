# YM-R430. Calibrating a three-time sign on a periodic transfer

## Result

For a positive periodic transfer and a bounded single-slice insertion with symmetric transition weights, the ratio of two successive first differences is a weighted mean of an explicit increasing function \(b_R(x)\) of the ordered transition ratio \(x\). For readings at \(s,s+1,s+2\), the parameter \(R=M-2s-2\) is twice the distance in time units from the middle reading to the midpoint of the period. Using \(b_R(q)\) in the three-time stencil puts the sign change of each pair exactly at the desired ratio \(q\). The calibration is exact at finite period \(R>1\), and \(0\le q-b_R(q)\le q^R\). A sign on one sum still mixes transition ratios and initial states. The application to a vacuum gap requires the same ordered continuum matching and dense testing as YM-R105 and YM-R151.

## Labels

**Conjectured** under the program's truth standard for the finite-period identity, the pair sign, and the conditional passage to the vacuum. The derivation and controls below use exact paper algebra. **Inconclusive** for the physical Wilson gap. No contraction, code validation, or new lattice measurement was run.

## Evidence

### 1. Periodic convention

Let \(X\) be a nonzero positive compact self-adjoint transfer. Fix \(M\) with \(Z_M=\operatorname{Tr}(X^M)<\infty\). For a bounded insertion \(A\) acting on one spatial slice define
\[
 C_A(k)=\frac{\operatorname{Tr}(X^{M-k}A^*X^k A)}{Z_M},
 \qquad D_A(k)=C_A(k)-C_A(k+1).
\]
Let \(s\) be a positive integer and \(R=M-2s-2>1\). All three readings at \(s,s+1,s+2\) are interior. The scalar calibration below also holds for real \(M\) satisfying these conditions. For a fine lattice transfer \(T\), step \(n\) in fine units, and period \(p\), take \(X=T^n\) and \(M=p/n\). The actual powers in each trace are then integral even if \(p\) is not divisible by \(n\).

In an eigenbasis of \(X\), write \(p_i=\lambda_i^M/Z_M\). The sum for \(C_A(k)\) is absolutely convergent for \(0<k<M\). Indeed the weighted arithmetic-geometric mean bounds its summand by
\[
 \frac{(1-k/M)\lambda_i^M+(k/M)\lambda_j^M}{Z_M}|A_{ji}|^2.
\]
The row and column sums of the squares of the matrix entries are bounded by \(\|A\|^2\). Equivalently, the numerator is the squared Hilbert–Schmidt norm of \(X^{k/2}AX^{(M-k)/2}\), with the trace identity justified by the Schatten Hölder inequality from \(\operatorname{Tr}(X^M)<\infty\). Zero-eigenvalue pairs have no contribution at interior times. Equal-eigenvalue pairs are independent of \(k\) and drop out of \(D_A\).

For every unequal pair \(\lambda_i>\lambda_j>0\), put \(x=\lambda_j/\lambda_i\). Its contribution to \(C_A(k)\) is \(p_i(|A_{ji}|^2 x^k+|A_{ij}|^2 x^{M-k})\). Suppose the two squared amplitudes agree. This holds for a self-adjoint \(A\). For general \(A\) the same pairing applies to the symmetrized readings \((C_A+C_{A^*})/2\) with both squared amplitudes replaced by their common average. All statements below use one of these paired readings. Write \(w_{ij}\ge0\) for \(p_i\) times the common amplitude.

For the real Wilson transfer, conjugation on the configuration wavefunctions preserves the physical space and commutes with the transfer. If \(A\) is multiplication by a bounded complex single-slice function, conjugation sends it to \(A^*\). The trace above is real, by its Hilbert–Schmidt norm representation. Thus \(C_{A^*}=C_A\) for such multipliers and symmetrization leaves the reading unchanged. These observations concern multipliers on one slice. For a word covering several time slices, the correspondence between reflected insertions and an adjoint transfer kernel, the effective free time length, and equality or symmetrization of amplitudes need their own checks.

### 2. Exact pair ratio and stencil

For an unequal pair the contributions to \(D(s)\) and \(D(s+1)\) are
\[
 \begin{aligned}
 d_{ij}&=w_{ij}x^s(1-x)(1-x^{R+1}),\\
 d'_{ij}&=w_{ij}x^s(1-x)(x-x^R).
 \end{aligned}
\]
In particular \(D(s),D(s+1)\ge0\). If \(D(s)>0\), the ratio \(D(s+1)/D(s)\) is the average of
\[
 b_R(x)=\frac{x-x^R}{1-x^{R+1}},\qquad 0<x<1,
\]
with weights \(d_{ij}/D(s)\). If \(D(s)=0\), there are no unequal positive pairs with nonzero weight and both differences vanish.

For \(t=-\log x>0\) the function \(b_R(x)\) equals
\[
 \frac{\sinh((R-1)t/2)}{\sinh((R+1)t/2)}.
\]
It strictly decreases as a function of \(t\). Its logarithmic derivative has the sign of the difference of \(y\coth y\) evaluated at \(y=(R-1)t/2\) and \(y=(R+1)t/2\), in that order. The function \(y\coth y\) is strictly increasing on \(y>0\), since \(\sinh y\cosh y>y\). This proves that \(b_R\) strictly increases on \(0<x<1\). Its endpoint limits are \(0\) and \((R-1)/(R+1)\). At \(R=1\) the later first difference \(D(s+1)\) vanishes identically and this strict calibration is unavailable.

For a target \(0<q<1\), set \(b=b_R(q)\). Then the stencil
\[
  L_b=bC(s)-(b+1)C(s+1)+C(s+2)
     =bD(s)-D(s+1)
\]
has the contribution \(d_{ij}[b_R(q)-b_R(x)]\) from each unequal pair. With nonzero pair weight its sign is positive for \(x<q\), zero for \(x=q\), and negative for \(q<x<1\). It always vanishes on equal pairs, including transitions inside a degenerate eigenspace. The folded polynomial for this sign is \(b-x+x^R(1-bx)=(1-x^{R+1})[b_R(q)-b_R(x)]\). The calibration uniquely places the zero at \(q\) within this stencil family. For a positive single-pair reading, equality at the target ratio is exact. A negative sum implies that at least one pair with a nonzero insertion amplitude has \(x>q\). In fact, if \(L_b<0\), the sum of \(d_{ij}\) over such pairs is at least \(-L_b/[(R-1)/(R+1)-b]\). This follows by bounding the magnitude of each negative factor \(b_R(q)-b_R(x)\).

### 3. What a return can use

One has
\[
 0<q-b_R(q)=\frac{q^R(1-q^2)}{1-q^{R+1}}\le q^R .
\]
For the same finite data \(L_q-L_b=(q-b_R(q))D(s)\) lies between zero and \(q^R C(s)\). If \(n a\to\tau>0\) at a fixed physical period \(\mathcal T=\lim p a\), the effective \(M\) first tends to \(\mathcal T/\tau\). One may then send \(\mathcal T\) to infinity in the returned volume limit. Along such a return \(R\) tends to infinity in the outer limit. Boundedness of the fixed positive-time readings in those limits makes the calibration error vanish. Sending the number of fine slices to infinity at a fixed \(\mathcal T\) alone leaves a finite \(R\).

Suppose the three reflected periodic readings for every finite complex combination of a dense word family match the ordinary readings \(\langle v,e^{-(s+j)\tau H}v\rangle\), \(j=0,1,2\), in one specified reconstruction. Assume the matching applies to the observable actually used, including any symmetrization, and the calibrated finite forms have nonnegative lower limit in that order. With \(Y=e^{-\tau H}\), the limit form is then nonnegative on the dense family and equals
\[
 \langle v,Y^s(q-Y)(1-Y)v\rangle.
\]
This is the three-delay continuum test of YM-R105 and YM-R151. By continuity and the spectral theorem it excludes \(q<Y<1\), equivalently energies \(0<E<-\log(q)/\tau\). The energy endpoint is allowed. The form annihilates the full fixed space. A single vacuum line or identification of chosen phases requires separate information. An average of an insertion reading and its adjoint reading in the limit cannot automatically be identified with either one. For a fixed finite set, a deterministic absolute per-reading error bound \(\epsilon_j\) gives an absolute stencil error at most \(b\epsilon_0+(1+b)\epsilon_1+\epsilon_2\); matrix tests require control of all finite complex combinations.

The calibration treats the forward and wrapped transition in a pair together. It recovers the intended single-pair zero using the common amplitude for the two directions. The four-delay YM-R91 stencil instead gives a nonpositive wrapped term, also for unequal directional amplitudes. The common-amplitude hypothesis is essential. The three-delay test can be applied to already matched raw periodic readings in its scope; it still includes transitions among excited states and does not supply a finite-volume vacuum comparison. An increase in period improves the calibration coefficient; it does not prove a uniform infrared estimate.

### 4. Exact controls

In all the two-state controls let \(X=\operatorname{diag}(1,x)\), \(A\) exchange the two states, \(q=1/2\), \(s=1\), and \(M=6\). Then \(R=2\), \(b=2/7\), and the common normalization is \(1+x^6\).

- At \(x=1/4\) the calibrated value is \(72/4097\). At \(x=q\) it is zero. At \(x=3/4\) it is \(-24/6755\), while the uncalibrated value using \(q\) is \(78/4825\). These follow by multiplying \(b-x+x^2(1-bx)\) by \(x(1-x)/(1+x^6)\); at \(x=3/4\) the calibrated bracket is \(-5/224\). The uncalibrated sign fails away from the exact midpoint as well as at the midpoint example in YM-R105.
- With \(x=3/4\) and the one-way insertion \(A=|0\rangle\langle1|\), the same calibrated stencil on \(C_A\) is strictly positive. Only its positive wrapped contribution survives. Symmetrization restores the negative value at half the strength of the exchange insertion.
- On \(X=\operatorname{diag}(1,1/4,3/4)\) let \(A\) connect the vacuum symmetrically with unit amplitude to each excitation, and use the same times. The pair contributions before the common division by \(Z_M\) are \(9/512\) and \(-15/3584\); their sum is \(3/224>0\). A slow state with a nonzero tested amplitude can be hidden by a faster state.
- On \(X=\operatorname{diag}(1,1/4,3/16)\) let \(A\) exchange only the two excited states. The pair ratio \(3/4\) gives a negative calibrated stencil, now with weight \((1/4)^6/Z_M\), while \(\lambda_1/\lambda_0=1/4<q\) and \(A\) annihilates the vacuum. A negative raw thermal value can arise in a transfer with the requested vacuum gap.

For a second hand calculation of the two-state values, substitute \(x^k+x^{6-k}\) in the traces before normalization. This gives the following triples of normalized readings.

| \(x\) | Common denominator of \((C(1),C(2),C(3))\) | Numerators |
|---|---:|---|
| \(1/4\) | \(4097\) | \(1028,\ 272,\ 128\) |
| \(1/2\) | \(65\) | \(34,\ 20,\ 16\) |
| \(3/4\) | \(4825\) | \(4044,\ 3600,\ 3456\) |

### 5. Overlap checked

- YM-R91, §§1–3, establishes the four-delay operator criterion and the exact nonpositive reverse term. YM-R105, “Two or three fixed delay values” and “An individual rigorously resolved sign,” already gives the three-delay vacuum criterion, the reverse term, and the exact midpoint false-pass example. The additional claim here is the \(R\)-dependent calibration and its strict finite pair-sign boundary.
- YM-R106, “Source and ordinary moments” and “A lattice sufficient estimate and its order,” uses the ordinary first differences, phase transfer, and ordered fixed-time bounds. YM-R151, §§2–5, gives the reflected whole-block formulation, the three-delay criterion, and a conditional mixture consequence. Neither application is replaced by the pair calculation.
- YM-N12c, “Reproduction,” reports finite-period stability of reflected Wilson curvature readings. It neither claims a vacuum spectral gap nor evaluates the calibrated criterion. YM-N13, “Stage 2,” reports center-twist ratios on a large comparison box. Those ratios are separate from the local paired-insertion stencil.

The source comparison used `rg -n '^#|backward|stencil|time ratio|spectral|Hermitian'` and direct reads of the named sections of these notes. The rational controls are evaluated in §4. There are no run outputs.

## Not done / not checked

GAP: No uniform lower bound for the calibrated forms on a dense family along the isotropic Wilson returns is supplied. No ordering of raw periodic signed sums separates vacuum transitions from all excited-state transitions. No dense-word identification from single-slice observables is supplied. Reflection and adjoint matching for multi-slice words must be checked against their actual normalization and placement. No numerical contraction, regulator budget, source patch, or continuum claim is made here.

## Resume here

Check the paired trace derivation independently, including the one-way insertion and the excited-only negative example. For a subsequent tensor-network procedure use independently justified intervals for the same three raw periodic readings, carry the signed error through the displayed stencil, and report the actual finite observable class and physical period.
