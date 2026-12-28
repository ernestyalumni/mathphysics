# YM-SEED71qj. Finite labels for sparse Wilson separators

## Result

Keep the hypotheses, actual boundary \(H_0\), separated sites, A and \({\cal G}\) of SEED71qi. In particular \(A=S\) or the eligible fixed T, \(\epsilon=d^{15}/\sqrt\beta\), \(r=\lfloor\beta^{1/4}/16\rfloor\), and all N selected links are unobserved at \(H_0\). For each fixed \(K>0\) a label \(L_i=L_i(H_0^i,W_i)\) using the local pins and radius-\(3r\) separator takes at most
\[
                       C_K d^{3/2}\log^{11/2}(2\beta)              \tag{1}
\]
bits per selected site and satisfies, for fixed \(p>1,\ 0<\alpha\le1\),
\[
 \boxed{\displaystyle
 {\cal G}(V_1,\ldots,V_N)\le {\cal G}(J_\alpha,L_{J_\alpha})
       +C_p N\epsilon^p/\alpha^{p-1}+C_K N\beta^{-K}.}              \tag{2}
\]
The labels describe the individual conditional link distributions without access to the sign. For \(N\le\beta^{K_0}\), \(d=\lfloor\beta^{1/40}\rfloor\), \(\alpha=\beta^{-1/16}\), expected length excluding the independent public indices is at most \(C_K N\beta^{-1/40}\log^{11/2}(2\beta)=o(N)\). Choose K and p after \(K_0\) and the desired inverse-polynomial error exponent.

## Labels

**Conjectured** pending independent review. **Source-claims** for the common-reference forecast and actual history geometry. The PI verified the label extension of the Hellinger comparison. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED60-rotation SEED71f-restoration SEED71qh-early-levels SEED71qi-sparse-separators
do
    git show ed67ee170:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A local approximation

At site i use the framed quaternion \(u=g_x V_i g_y^{-1}\) of SEED71qh §1. Both frames use only \(H_0^i\). Write \(P_w\) for its law given \(H_0^i,W_i=w\) in SEED71qi (3), with Haar density \(p_w\). It is a mixture with probability weights of \(\exp(b\cdot u)/Z(b)\), \(|b|\le6\beta\), where Z normalizes against Haar. Indeed conditioning first on all other links gives that normalized staple density, with the frame change fixed. The mixture retains the actual posterior weights.

In the positive hemisphere put \(u(z)=(\sqrt{1-|z|^2},z)\). On the cap
\[
       {\cal D}=\{u(z): |z|\le C_K'\delta\sqrt{d\log(2\beta)}\},
                         \qquad \delta=\beta^{-1/2},
\]
the radius tends to zero. By SEED71qh (2), \(E P_{W_i}({\cal D}^c)\le C_K\beta^{-K}\) for sufficiently large \(C_K'\). This uses the genuine history average.

Partition the z ball by cubes of side \(\delta\) with deterministic ownership of boundaries, using \(O_K((d\log(2\beta))^{3/2})\) boxes. About each cube center extend to the complex polydisk of radius \(2\delta\) by the analytic square root of \(1-\sum z_l^2\) near one. Its derivative is uniformly bounded. Thus \(|\operatorname{Im}u(z)|\le C\delta\), and the bilinear identity \(\sum u_l(z)^2=1\) gives \(|\operatorname{Re}u(z)|\le1+C\delta^2\). Hence
\[
       \left|\frac{e^{b\cdot u(z)}}{Z(b)}\right|
                   \le C e^{|b|}/Z(b)\le C'\beta^{3/2}.            \tag{3}
\]
The last estimate integrates on a chord ball of radius \((1+|b|)^{-1/2}\) about a maximizer. The uniform analytic bound passes to the mixture. The density is relative to Haar, without an additional chart factor.

In the coordinates \((z-z_0)/\delta\) centered at each box center the Taylor coefficients of multi-index j are bounded by \(C\beta^{3/2}2^{-|j|_1}\) by Cauchy. Truncating at degree \(C_K''\log(2\beta)\) in each variable gives supremum error at most \(\beta^{-K}\) by geometric summation on the box. Round real coefficients to mesh \(\beta^{-K}\) divided by the number of coefficients per box. This at most doubles the error and takes \(O_K(\log(2\beta))\) bits per coefficient. The rounded list is the label in (1), and both approximants lie in a piecewise polynomial space of dimension at most
\[
                        D_K=C_K d^{3/2}\log^{9/2}(2\beta).          \tag{4}
\]
The grid and degrees are fixed. Bounded conditional integration gives measurable coefficients. The bit count excludes computing these integrals.

Take the nonnegative part of the rounded polynomial on the cap and zero elsewhere, then normalize to obtain a trial \(Q_{L_i}\). Use probability Haar if the mass vanishes. Pre-normalization first-norm error is at most \(2\beta^{-K}+P_w({\cal D}^c)\). Normalization costs at most that much again, including the vanishing case. Thus in the squared Hellinger convention of SEED71qi,
\[
                         E h^2(P_{W_i},Q_{L_i})\le C_K\beta^{-K}.   \tag{5}
\]

### 2. Two centered numerators at the same history

At site i let H include \(H_0\) and any deterministic assignment of the other sites to absence, their link or their label. By SEED71qi §1 the same kernel \(P_w\) applies given H,w,A. Write \(P,P_L\) for the actual laws of u given H and given \(H,L_i\), respectively. These are true mixtures over \(P_w\), including any information about w in the other readings. By conditional convexity and SEED71qi (4),
\[
      \|h^2(P_L,P)\|_{L^p(H,L_i)}\le C_p\epsilon,\qquad
                 E h^2(P_{W_i},P_L)\le4 C_K\beta^{-K}.              \tag{6}
\]
For the second inequality pass through \(Q_{L_i}\), using the triangle inequality, conditional convexity over \(W_i\) and (5). The expectation in (5) is unchanged by adding the other readings and averaging over their true values.

Put \(b=E[A\mid H,W_i]-E[A\mid H]\), \(b_L=E[b\mid H,L_i]\). Use \(p_0,p_L\) for the densities of \(P,P_L\). At every argument,
\[
 E[b p_{W_i}\mid H]
    =E[b_L(p_L-p_0)\mid H]+E[b(p_{W_i}-p_L)\mid H].
\]
The squared gain of the link at H integrates the square of this numerator divided by \(p_0\). Split the square with factor two and apply Cauchy on differences of square roots as in SEED71qi (5). In both terms the conditional second moment of the sum of square roots is at most \(4p_0\). This yields the bound
\[
            8 E[b_L^2 h^2(P_L,P)+b^2 h^2(P_{W_i},P_L)\mid H].
\]
Let \(g_i^V,g_i^L\) be the respective mean gains over H for the original link and label. Since \(|b|,|b_L|\le2,\ E b_L^2=g_i^L\), (6) and Hölder give
\[
              g_i^V\le C_p\epsilon(g_i^L)^{1-1/p}
                                        +128 C_K\beta^{-K}.        \tag{7}
\]
The approximation in (5) enters only as an error bound. All posterior updates are at the original joint law.

### 3. Aggregate cost

Repeat the polynomial interpolation of SEED71qi §4 with L in place of W. At independent probabilities \(x,y,1-x-y\), (7) and concavity give
\(F_x\le C_p\epsilon N^{1/p}F_y^{1-1/p}+128 C_K N\beta^{-K}\).
Integrating along \((1-t,\alpha t)\) and maximizing over \(F_y\ge0\) proves (2). The fixed-size subset variant there applies as well. In SEED71qi (8) retain \(E m_c^2,\ E(m_0-m_c)^2\) and \({\cal R}_{\rm after}\), replacing only the original selected-list gain by the right side of (2).

## Not done / not checked

**GAP:** The additive forecast and interpolation prices need not vanish for exponentially large lists. Neither a numerical evaluation of the coefficients nor a bound on the sparse-label gain is proved. The supplied levels and unselected rows remain in the budget. Keep the original cutoff order and the distinction between a sign estimate and a continuum gap.

## Resume here

Use the finite-dimensional space only to control an envelope of actual forecasts. On the complement of a small exceptional set, one random threshold bit could then suffice at each selected separator.
