# YM-SEED33b. A finite staple test for the entire middle information

## Result

Use the interleaved dyadic order of SEED32 throughout. At every step average a polynomial of the **four components of one staple vector** under two conditional laws, with and without the inner target. Their mixing distributions include all the other late links. Equations (7)–(9) approximate the complete middle term \(I(\bar X;Y\mid\bar Y)\) to absolute error \(s^{-2}\), including the single signed subtraction for the physical label. This includes the earliest splits. The test needs no lower bound on the reference probability of a nonempty bit cell.

The number of scheduled bits is \(O(m\log(2+\beta m s))\). The degree in each of the four variables is \(O((1+\beta)(1+\beta+\log(2+ms)))\) for \(\beta\ge1\). In particular it is \(O(\log^2 s)\) if \(\beta=O(\log s)\) and \(m=O(s^3)\). The number of distinct prefixes can still be exponential and the conditional expectations remain nonlocal. No claim of efficient acquisition is made.

There is also a first-degree comparison for just the later bits. Its **squared** error in the signed square-root representation is \(O(m(\beta\delta_l^2)^2)\), improving the precision range of the pure tail bound when the linear response is controlled.

## Labels

**Conjectured** pending independent review. **Source-claims** for the Wilson geometry in SEED16 and SEED32–33. A same-family collaborator contributed the signed square root of relative entropy and the small-tilt comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED16-double SEED31b-binary SEED32-dyadic SEED33-local
do
    git show a9e1228d8:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Fixed target, original histories

On the same periodic Wilson torus as SEED33 take \(T=\bar X=(B_X,A(X))\). More generally T may be any reading of the complement \(\Xi\) of the Y list. Keep \(B_Y,\ U,\ C(Y),\ \bar Y=(B_Y,C(Y))\) and use natural logarithms. For \(m=0\) the information is zero. Otherwise put
\[
 L=\left\lceil\log_2\max(2,24\beta m s)\right\rceil,\qquad
 N=4mL,\qquad \mathcal C_T=I(T;C(Y)\mid B_Y).
\]
Here m counts late links in U and \(J_L\) consists of the first L complete levels. By the chain rule and the tail calculation of SEED31b (1) applied **before** C,
\[
 \begin{split}
 I(T;Y\mid\bar Y)
      &=\sum_{r=1}^N I(T;b_r\mid\mathcal H_r)-\mathcal C_T+\eta,\\
 \mathcal H_r&=(B_Y,b_1,\ldots,b_{r-1}),\qquad
       0\le\eta=I(T;U\mid B_Y,J_L)\le1/(2s^2).
 \end{split}                                                       \tag{1}
\]
In fact \((B_Y,U)\) determines C. The proof of the tail bound uses only the diameter of U in a cell, hence also applies when the label is absent. The subtraction in (1) concerns the exact C, including its frame paths, without any rounding beyond the original definition of C. It can be kept exact or paid separately. Discarding the subtraction is a valid upper estimate but can lose an order-one quantity.

Fix bit r on link e and abbreviate \(\mathcal H_r\) to \(\mathcal H\). Under this history the reference for e is normalized Haar \(\lambda\) on its current cell. Use \(\lambda_b\) for the restriction to bit outcome b normalized to one and \(p_b^0\) for that outcome's mass under \(\lambda\). Omit zero-mass outcomes. Put \(X_*=(\Xi,U_{\ne e})\). Given \(\mathcal H,X_*\) the current bit probability is \(p_b^0 h_b(S_e)\) with
\[
        h_b(S)=\frac{\int e^{\beta S\cdot w}\,d\lambda_b(w)}
                        {\int e^{\beta S\cdot w}\,d\lambda(w)},
                       \qquad |S_e|\le6 .                          \tag{2}
\]
This is the six-staple identity of SEED33. Neither C nor an unobserved value of the selected link enters \(X_*\). The prelabel step is valid even on the positive time facet because the whole C contribution was removed once in (1).

Use the true mixtures
\[
          u_b=E[h_b(S_e)\mid T,\mathcal H],\qquad
          v_b=E[h_b(S_e)\mid\mathcal H].
\]
The target T is measurable in \(X_*\), so these are densities of the two bit laws against \(p_b^0\). Consequently, with \(f(u,v)=u\log(u/v)-u+v\),
\[
                I(T;b_r\mid\mathcal H)=E\sum_b p_b^0 f(u_b,v_b).
                                                                    \tag{3}
\]
All expectations outside the summation use the actual earlier readings and target, including their joint probabilities. The conditional law of the staple in (2) must be averaged in the two indicated ways **before** taking f. In particular, conditioning on the other late links as additional observed data would in general compute a different information.

### 2. Uniform polynomial approximation, including the earliest cells

Use a chord diameter bound \(\delta\) for this cell, at most 2. For instance take \(\min(2,\delta_j)\) when \(r\) is in level \(j+1\). Choose a unit representative \(w_*\) in the cell, and put
\[
       x=S/6,\qquad z=(w-w_*)/\delta,\qquad a=6\beta\delta,\qquad
                    \rho=1+\frac1{8(1+a)}.
\]
Null cells can be ignored. The common exponential at the representative cancels, so the two integrals use \(\exp(a x\cdot z)\) with \(|z|\le1\). For actual real staples,
\[
                         e^{-a}\le h_b(S_e)\le e^a,                \tag{4}
\]
since the original exponent has range at most a. The reference mass of a child does not occur in (4).

Consider the function of four complex variables x given by the same ratio. Substitute \(x_j=(\xi_j+\xi_j^{-1})/2\) with \(\rho^{-1}\le|\xi_j|\le\rho\). Then \(|\operatorname{Im} x|\le2(\rho-1)\) and \(|\operatorname{Re} x|\le2\rho\le9/4\). Thus every exponent has imaginary part at most \(1/4\) in magnitude. The real part of the denominator is at least \(e^{-9a/4}/2\) and the numerator has absolute value at most \(e^{9a/4}\). The Laurent expansion is analytic on a neighborhood of this closed product of annuli. The coefficient of index \(k\in\mathbb Z^4\) has magnitude at most \(2e^{5a}\rho^{-\|k\|_1}\), by the coefficient integral on the outer or inner circle in each coordinate as the sign requires.

Keep \(|k_j|\le n\) for every j. By invariance under each inversion \(\xi_j\mapsto1/\xi_j\), and the identity \((\xi^k+\xi^{-k})/2=T_k(x)\) for the Chebyshev polynomial, the truncation is a real polynomial \(P_{b,n}(x)\) of degree at most n in each variable. On the unit circles, summing the discarded coefficients gives
\[
     \sup_{x\in[-1,1]^4}|h_b(6x)-P_{b,n}(x)|
       \le E_n(a):=16e^{5a}[17(1+a)]^4\rho^{-n}.                   \tag{5}
\]
Indeed choose any one of four excessive coordinates. Its tail sum is \(2\rho^{-n}/(\rho-1)\) and each of the other three contributes \(1+2/(\rho-1)\). This proves (5) even on the full real cube. Use (4) for the smaller ball of actual staples.

### 3. Absolute error and physical use

In the two conditional means defining \(u_b,v_b\), replace \(h_b(S_e)\) by \(P_{b,n}(S_e/6)\). Project the resulting two real numbers separately onto \([e^{-a},e^a]\), giving \(\widehat u_b,\widehat v_b\). This projection only reduces the error by (4). Denote the right side of (3) with these substitutions by \(I_{r,n}\). The clipped estimates need not be normalized densities. We continue to use the displayed f including both linear terms. Its partial derivatives have magnitudes at most \(2a\) and \(e^{2a}\) on the rectangle. Hence
\[
                 |I_{r,n}-I(T;b_r\mid\mathcal H_r)|
                                \le 2e^{2a}E_n(a).                \tag{6}
\]
The inputs are at most \((n+1)^4\) conditional tensor-product polynomial moments in each law per history. The two scalar response functions at that history use the same moments.

For all steps one may take
\[
 \begin{split}
    a_*&=12\beta,\\
    n&=\left\lceil16(1+a_*)\log\!\left(
          64Ns^2e^{7a_*}[17(1+a_*)]^4\right)\right\rceil,\\
    \mathcal S_T&=\sum_{r=1}^N I_{r,n}.
 \end{split}                                                       \tag{7}
\]
Indeed \(\log\rho\ge1/(16(1+a))\), and (6) is then at most \(1/(2Ns^2)\). Summation and (1) give the two-sided finite bound
\[
 \boxed{\displaystyle
   \mathcal S_T-\mathcal C_T-\frac1{2s^2}
      \le I(T;Y\mid\bar Y)
      \le\mathcal S_T-\mathcal C_T+\frac1{s^2}.}                     \tag{8}
\]
In particular for the middle term the exact limiting test is
\[
                       \mathcal S_{\bar X}-\mathcal C_{\bar X}=o(1).
                                                                    \tag{9}
\]
The same comparison holds for every \(T=R_i\) with identical degrees and the prescribed common order. Thus summing (8) with the nonnegative weights \(((i+1)^3-i^3)/s^3\) costs at most \(((D-1)^3-H^3)/s^5\) in absolute error. To use this in place of information terms in a divergence argument, one must match the reading on both sides of the estimate. For example (8) estimates the full Y information of a skin. It does not turn the polynomial moments into the derivatives of a finite J predictor.

The coefficient integrals, conditional moment functions and remaining expectations in (7) are mathematical inputs. No approximation errors for those inputs have been assumed to vanish. If clipped inputs have additional pointwise errors bounded by \(e_{r,b}^{(1)},e_{r,b}^{(2)}\), the further price is at most
\(\sum_r E\left[e^{2a_r}\sum_b p_b^0(e_{r,b}^{(1)}+e_{r,b}^{(2)})\right]\)
by the same derivative bound, with \(a_r\) the actual chosen oscillation bound. Any estimate of \(\mathcal C_T\) or of the outer expectations needs its own error. The polynomial localization is a statement about the function tested on each latent complement. Evaluating it can still require solving a large conditional problem.

### 4. A lower degree alternative late in the tree

Suppose the first l levels have been read and \(\alpha_l=\beta\delta_l^2\le1\). For each later bit use its Haar reference above, and define
\[
    d_b=\int w\,d\lambda_b-\int w\,d\lambda,\qquad
    \Delta S_e=E[S_e\mid T,\mathcal H_r]-E[S_e\mid\mathcal H_r].
\]
Set
\[
    \mathcal P_l(T)=
       \sum_{r>4ml} E\sum_b p_b^0\,|\beta d_b\cdot\Delta S_e|^2 ,
\]
where the sum now goes to infinite precision. Then
\[
 \boxed{\displaystyle
  \left|\sqrt{2 I(T;U\mid B_Y,J_l)}-\sqrt{\mathcal P_l(T)}\right|
                                 \le C\sqrt m\,\alpha_l .}          \tag{10}
\]
In particular an improvement is possible already at the first power of the local staple, provided its conditional response is small. For example with \(g\to\infty\), \(\delta_l\le 1/(\sqrt\beta\,m^{1/4}g)\) makes the error vanish. The information-only criterion of SEED32 uses \(m^{1/2}\) in that denominator. The extra price in (10) is the linear conditional moment itself.

For the proof at one later bit in level \(j+1\), set \(L_x\) equal to the oscillation of the exponent in (2) for the given completed staple. By SEED33 (3),
\(E\exp(L_x^2/(288\alpha_j))\le2^{3/2}e^{1/4}\).
Work in \(L^q\) of the true experiment with an extra child drawn independently from its Haar probabilities given the history. For each fixed finite \(q\ge1\),
\[
 \begin{split}
    \|h_b-1\|_q&\le C_q\sqrt{\alpha_j},\qquad
         \|h_b\|_q+\|1/h_b\|_q\le C_q,\\
    \|h_b-1-\beta d_b\cdot S_e\|_q&\le C_q\alpha_j .                \tag{11}
 \end{split}
\]
The first line follows from \(e^{-L_x}\le h_b\le e^{L_x}\). For the second multiply the exponent by a scalar t varying from zero to one. The first log derivative is a difference of means of an observable of range \(L_x\) and the second log derivative a difference of variances. The second derivative of the ratio is bounded by \(2 e^{L_x}L_x^2\). Its first derivative at zero is exactly \(\beta d_b\cdot S_e\). Taylor's formula and the exponential moment prove (11). The same bounds pass to the two conditional means with correspondingly averaged linear terms, by Jensen including the inverse powers. No lower bound on \(p_b^0\) was used.

Define the signed square root
\[
    F(u,v)=(u-v)\left(2\int_0^1
                   \frac{1-t}{v+t(u-v)}\,dt\right)^{1/2}.
\]
Taylor's integral identity yields \(F^2=2f\). The absolute difference between F and \(u-v\) is at most
\[
   |u-v|(|u-1|+|v-1|)(1/u+1/v).
\]
Indeed use \(|\sqrt A-1|\le|A-1|\) and the minimum of the two denominators. Apply (11) and Hölder with three sixth norms to get
\[
            \|F(u_b,v_b)-\beta d_b\cdot\Delta S_e\|_2
                                                     \le C\alpha_j.
\]
Sum the squared errors in the direct sum over bits. There are \(4m\) terms per level and \(\alpha_{j+1}=\alpha_j/4\), so the sum is bounded by \(C m\alpha_l^2\). The exact squared norm is twice the information by (3) and the chain rule through all finer levels. To justify passage to the limit one may bound the omitted information by SEED32 (4) **before** the C subtraction at an arbitrarily fine level, whose bound tends to zero. The reverse triangle inequality proves (10).

For the original fine target keep the identity
\[
 I(T;U\mid\bar Y,J_l)
    = I(T;U\mid B_Y,J_l)-I(T;C\mid B_Y,J_l).
\]
If \(\sqrt m\,\alpha_l=o(1)\) then vanishing of the left side is equivalent to
\[
              \tfrac12\mathcal P_l(T)-I(T;C\mid B_Y,J_l)=o(1).     \tag{12}
\]
Indeed the subtracted term is uniformly bounded by the fixed label entropy. If either difference vanishes then its two terms are bounded, hence (10) permits squaring with an absolute \(o(1)\) error. No additive small error after squaring is asserted without that bound.

## Not done / not checked

**GAP:** Equations (8)–(9) specify a signed local moment criterion for the conditional information averaged over the prescribed early data. They do not supply the needed estimate of the conditional moments. The inner reading includes the original physical label and early links. Conditioning only on a scalar probe would change the criterion. The possible degree growth \(O(\log^2 s)\) uses the additional hypothesis \(\beta=O(\log s)\). The finite bound (8) itself has no such hypothesis. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) take the cutoff at fixed issued outer index and then the original outer returns. Other terms of SEED16 (15), other masks and the continuum gap remain open.

## Resume here

For the signed linear contrast at a late bit, write the two expectations of the same staple as conditional expectations in the original Wilson field. Determine how much of their difference is already explained by the outer links in the common prefix and how much is added by the remote reading. An absolute bound requires summing over the actual prefixes and target distribution.
