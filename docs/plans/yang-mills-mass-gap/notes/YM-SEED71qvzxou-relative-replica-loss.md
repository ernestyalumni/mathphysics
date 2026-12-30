# YM-SEED71qvzxou. Thermal Schmidt bounds and relative error in the odd replica response

## Result

Use SEED71qvzxot (OT) on its raw link space. Let \(\rho=T^m/Z_m\), \(\zeta=1-\operatorname{Tr}\rho^2=1-e^{-K_m}\) and \(q=Ct^{-3/2}\). Let J be **any** set of spatial links with r vertex-disjoint mixed plaquettes. The two reduced states and the odd response obey
\[
 \boxed{\displaystyle
 \max(\|\rho_J\|,\|\rho_{J^c}\|)\le q^r,\qquad
 \frac{\|\Pi_- A_J\|_2}{\|L\|_2}\le q^r\, \sqrt{\zeta/2}\,
 \Big(E_\nu \prod_{f\in R} B_f\Big)^{1/2} . }            \tag{1}
\]
Norm without a subscript is operator norm. Here R is the marked face set, and the probability law and polynomial prices on the right are defined in §2. That expectation is controlled **on average over placements**, with no assertion of uniform boundedness for a specified face conditional on rare odd weight. Consequently the discarded portions of the odd length in OT are \(o(\sqrt\zeta)\) and the corresponding errors in the signed integral are \(o(\zeta)\). These conclusions include sequences on which \(\zeta\) is arbitrarily small. They do not estimate \(\zeta\) on the retained interval.

**Conjectured** paper proof under the program convention, using the **Source-claims** of OT and OS (1). The starting point for comparison is R428c L6a for a set of parallel links in the vacuum. Here no transitivity of the gauge action on all of J is assumed. The physical Hilbert space sits inside the product of the raw link spaces. Entanglement after a different gauge fixing need not have this size.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only a86a24ae9 "$N" | grep -E 'R428c-wilson-schmidt|SEED71qvzx(os-|ot-)'
~~~

## 1. Independent rotations of the fitting factors

Write \(\Psi(x,y)=T^{m/2}(x,y)/\sqrt{Z_m}\). It is a unit vector on the two raw slices. View it as a Hilbert–Schmidt kernel across \(x_J\) versus \((x_{J^c},y)\). Its top singular value squared is \(\|\rho_J\|\). Take a pair of nonnegative unit singular vectors f and g at this value. Indeed the kernel is positive and compact, so one can maximize with absolute values. Moreover f can be taken invariant under the restriction of all slice gauge rotations to the J factors. The reduced operator commutes with these rotations since the full kernel is invariant under simultaneous rotations of the two parts of x. Average a nonnegative top vector, which leaves a nonzero vector since it has positive integral. Renormalize and use its singular partner.

Let B be the sum of the r marked face prices at x. Weighted Cauchy gives
\[
 \|\rho_J\|\le
   \left(\int\Psi^2 e^{tB/2}\right)
   \left(\int f(x_J)^2 g(x_{J^c},y)^2 e^{-tB/2}\right).
\]
The first factor is at most \(2^{3r/2}\) by OS (1). In the second factor rotate **only** the J inputs at one turn of each mixed face where adjacent flags differ. The rotations preserve f and leave g untouched. Each turned face sees exactly one occurrence of the corresponding Haar variable. The r angles can be averaged independently, giving \(J_0(t/2)^r\) in the notation of OT. This proves the reduced bound, with the same argument after exchanging J and its complement.

More generally r can count an ordered family of distinct mixed faces each introducing a transition vertex not used as a transition in any earlier face. A transition is a corner with unequal incident flags. Only transitions retain the gauge variables in the face product. Integrate in reverse order.

For example if J is a matching of k links, this gives the sharper exponent k up to constants:
\[
                    (c t^{-3/2})^k\le\|\rho_J\|
                                      \le(C t^{-3/2})^k .           \tag{2}
\]
For each direction and axial layer, consider the transverse plane of parallel edges. Start from every unselected position and direct a spanning forest toward these roots. If the entire plane is selected, sacrifice one selected root there. Process selected nonroots with parents first. Use the face between each selected edge and its parent. Both transverse edges are unselected by matching. The selected edge supplies fresh transition vertices because the only possible prior transitions are endpoints of previously processed matching edges or sacrificed roots. The same faces work for the complement since transitions are unchanged. The number f of full planes satisfies \(f\le k/(2m)^2\). The loss \(t^{3f/2}\) is absorbed into the absolute constant to power k along the given sequence.

For the lower bound fix the inputs outside J in the positive purification. As a function of one link it is a positive mixture of spherical tilts of strength at most \(3t\), by the half magnetic and single electric incidence. The maximum of a tilt divided by its Haar integral is \(1/J_0(|a|)\le C t^{3/2}\) for \(|a|\le3t\). This remains true for mixtures and after integrating earlier variables. Thus for each fixed exterior the integral over J is at least \((c t^{-3/2})^k\) times its supremum. Multiply by that integral, compare the supremum times the integral with the integral of the square and integrate the exterior. Testing the constant unit function on J proves the lower bound.

## 2. The signed kernel

Let \(\Omega=\Pi_- L/\|L\|_2\) in the notation of OT, a signed kernel on X,Y where each endpoint consists of two replicas. Its squared mass is \(\zeta/2\). Write \(\nu\) for the probability measure with density \(2|\Omega|^2/\zeta\). For each spatial plaquette f put
\[
                 B_f=(1+t c_f(X_1))^2(1+t c_f(Y_1))^2.
\]
The subscript 1 denotes replica one. For nonempty R consisting of r disjoint mixed faces, let \(\tau\) exchange J on both endpoints. By cyclicity, since all operators here commute with full exchange,
\[
 \|\Pi_- A_J\|_2^2/\|L\|_2^2
       =\langle\Omega,S_J\Omega S_J\rangle
       \le\int |\Omega|^2\prod_{f\in R}\frac{B_f}{B_f\circ\tau}.      \tag{3}
\]
The inequality is weighted arithmetic-geometric mean paired by the involution. The kernel and all numerator prices are unchanged by independent spatial gauges at each endpoint in each replica. Average the denominator at one transition per face exactly as in OT. Each of the \(2r\) Haar integrals is at most \(C t^{-3/2}\) since
\[
 \int(1+t c(u))^{-2}du\le C\int_0^2 y^{1/2}(1+ty)^{-2}dy .
\]
This proves the second assertion in (1), including the empty witness convention. One must use the signed kernel or equivalent half-density weights. In a thermal eigenbasis, with probabilities \(p_i\), squared entries of \(A_J/\|L\|_2\) carry \(\sqrt{p_i p_j p_k p_l}\). A calculation with \(p_i p_j p_k p_l\) would address a different operator.

## 3. An elementary floor on the signal

For completeness \(\zeta\ge\exp(-Ctm)\). This very weak lower bound is only used to compare probabilities of exceptional fields. R428c F gives a stronger comparison. Here is a direct proof. Take the raw transfer \(M D M\) with M the magnetic half weight and D the product of electric convolutions with density \(e^{-t c}/J_0(t)\). Its positive unit top vector \(\phi\) is gauge invariant. Let f be the normalized trace around one spatial face, \(g=f-\langle\phi,f\phi\rangle\). Then \(g\phi\) is physical and orthogonal to \(\phi\).

On the four chosen links the product convolution dominates \(c_0|g\rangle\langle g|\) with absolute \(c_0>0\). Indeed f is linear in each quaternion separately, the eigenvalue on a linear function of one link is the mean scalar coordinate in the normalized tilt, increasing in t by its variance and positive at 1. Constants have eigenvalue one and \(\|g\|\le2\). At fixed other links the ratio of any two values of \(M\phi\) is at most \(e^{Ct}\), by the eigenfunction equation: only finitely many magnetic factors and four output electric factors change. Thus
\[
       \int g^2 M\phi\ge c e^{-Ct}\int M\phi
\]
over the selected links, since the Haar variance of f is \(1/4\). The remaining convolution has positive kernel. Also the four selected convolution densities have product at most \(e^{Ct}\). Applying the lower comparison to \(\langle g\phi,Tg\phi\rangle\) and the latter upper bound to \(\langle\phi,T\phi\rangle\) gives \(u_2\ge e^{-C't}\) for the physical ratio by min–max. Now \(\zeta\ge S_m/(1+S_m)\) gives the claim.

## 4. Averaging the marked prices

Under either ordinary two-ring endpoint law or its translate by full swap at one cut,
\[
         E\prod_{f\in R} B_f\le C_0^{|R|}                           \tag{4}
\]
for any distinct spatial faces. Use \((1+y)^2\le C e^{y/2}\) and the joint face bound at both endpoint slices in the relevant replicas. By the squared triangle bound, the density \(|\Omega|^2\) is dominated by the average of these two laws.

Let \(\mathcal F\) be the N spatial faces, \(M=(1+2t)^4\), so \(1\le B_f\le M\). Under either reference law, expanding each exponential by the secant on \([0,M]\) and then applying (4) gives
\[
 E\exp\left(M^{-1}\sum_{f\in\mathcal F} B_f\right)
       \le \sum_{R\subseteq\mathcal F} [(e-1) C_0/M]^{|R|}
       \le \exp(C_1 N/M).
\]
For a fixed sufficiently large \(C_2\), the event \(\sum B_f>C_2N\) thus has \(\nu\)-probability at most \(2\zeta^{-1} e^{-N/M}\). We claim, writing \(\sum^*\) for ordered tuples of distinct faces,
\[
          \sum_{f_1,\ldots,f_r}^{*}
                 E_\nu \prod_i B_{f_i}\le (C N)^r
                                                \quad(1\le r\le N). \tag{5}
\]
For \(r\le m^2\) use the r-th power of the sum on the good event. On the complement use \((NM)^r\) and the probability bound. Indeed \(m^2\log M+Ctm=o(N/M)\). For \(r>m^2\), apply (4) directly with the factor \(2/\zeta\), absorbed into \(C^r\) by §3. This proves (5). By Cauchy the same estimate, changing C, holds for the sum of the square roots of the expectations. In particular no uniform bound for an individual conditional face was used.

## 5. Relative errors in both tests

For each proper nonempty J form the connected components of its selected links as in OT §3. Take one mixed face per component, using a deterministic rule on the component alone. This is possible because any selected link on its witness face would belong to the component. The faces are vertex-disjoint. For a specified witness face and size l the number of possible connected components is at most \(C^l\), by rooting on a boundary link. For a tuple of r component sizes, sum the square root factors in (1) over distinct witness faces by (5). Dropping incompatible component restrictions after this bound and dividing by \(r!\) for the order gives, with \(z=e^x\) and \(C z<1\),
\[
 \sum_{J\ne\varnothing} z^{|J|}
       \|\Pi_- A_J\|_2/\|L\|_2
 \le \sqrt{\zeta}\left\{\exp\left(\frac{C N t^{-3/2} z}{1-Cz}\right)
                                      -1+z^N\right\}.               \tag{6}
\]
The full pattern has odd norm ratio \(\sqrt{\zeta/2}\). The same formula without the factor \(\sqrt\zeta\) holds for full norms by OT. Both hold after the mixed-face truncation.

At \(x\le x_0\) integrate the termwise derivative by (6). Differentiating the normalization of \(\psi_x\) also costs at most \(C\sqrt\zeta/\log t\): the odd numerator divided by \(\|L\|_2\) is \(O(\sqrt\zeta)\), the denominator ratio is at least one and the integral of the full derivative norm divided by \(\|L\|_2\) is \(O(1/\log t)\) by the unsigned sum. Thus
\[
 \int_{-\infty}^{x_0}\|\Pi_-\psi'_x\|_2\,dx
       \le C\sqrt\zeta/\log t,\qquad
 \int_{-\infty}^{x_0}|(\|\Pi_-\psi_x\|_2^2)'|\,dx
       \le C\zeta/\log t.                                           \tag{7}
\]
This uses the same initial interval as OT.

On \([x_0,0]\) the OT differences between full and restricted integrals cost \(e^{-c Vt^{-3/2}}\) in absolute value. This is \(o(\zeta)\) by §3, so it suffices for both relative claims. In particular the restricted signed integral in OT (9), without its factor two, is \((\zeta/2)(1+O(1/\log t))\) on that interval. It is still necessary to bound its main value on the true physical family. These error estimates leave the physical threshold and the continuum gap open.

## 6. Fixed marked sets

For each **fixed** integer k, a specified face satisfies \(E_\nu B_f^k\le C_k\). Indeed \(B_f^k\le M^k\), and (4) for \(B_f^k\) holds with a constant depending on k by the same exponential comparison. Apply the secant argument to the empirical average of these k-th powers. Its exceptional probability under \(\nu\) is at most \(2\zeta^{-1}e^{-N/M^k}\) at a sufficiently large fixed threshold. This pays the upper bound \(M^k\) since \(tm=o(N/M^k)\). Spatial translation and axis permutation invariance of the signed squared kernel give the same expectation at each face. Hölder now yields a constant depending on k for any specified set of k faces. This does not give an absolute base raised to k uniformly over growing k. The placement average in §4 supplies that different estimate.

The weighted calculation (3) also holds for the ordered fresh-transition family in §1. Under a rotation at a corner without a transition, the two consecutive first-replica rotations cancel or neither is used. The numerator prices and signed density remain invariant, and each denominator rotation at the new transition occurs exactly once there. Integrating in reverse order gives the same Haar factors. In particular a matching admits \(k-f\) witnesses in the odd estimate, still multiplied by the marked-price correction in (1). The fixed-k argument above does not remove that correction uniformly in k.

## 7. Uniform estimates for growing prescribed sets

The PI review suggested scaling the tilt with the number of witnesses. One can instead cap the product of all tilts together and use disjoint translated copies. This gives an estimate at the original scale down to a floor that is exponentially small in t. With \(h_*=\log(2/\zeta),\ V=(2m)^3\), for **every prescribed** ordered family of r fresh transitions as in §1,
\[
 \frac{\|\Pi_- A_J\|_2}{\|L\|_2}
    \le C\sqrt{\zeta}\left[(C_4 t^{-3/2})^r
                               +r\sqrt{h_*/V}\right].                \tag{8}
\]
In particular for every fixed \(\delta>0\) the second term is absorbed by the first uniformly through
\(r\le(2/3-\delta)\log m/\log t\), by §3. For all r the second term can be replaced by \(C(1+\log m/\log t)\sqrt{h_*/V}\), by applying the bound to the first \(\lceil 2\log m/\log t\rceil\) witnesses whenever r exceeds that number. The first term at this cutoff is \(m^{-3+o(1)}\). The resulting floor is at most \(m^{-1+o(1)}\). This is a statement about one pattern at a time. Do not multiply the floor by all the choices when proving (6).

To prove (8), put
\[
 Y_R=\min\!\left(M,\ 8^{-r}
       \exp\left[\tfrac t2 \sum_{f\in R}
                         (c_f(X_1)+c_f(Y_1))\right]\right).
\]
Choose s disjoint translates of the face set R in the sense of **distinct faces**, not necessarily disjoint vertices. A greedy packing gives \(s\ge V/r^2\) since an already used translate conflicts with at most \(r^2\) translation labels, by matching a pair of faces of equal orientation. Write \(Y_i\) for the s translated quantities. Under either ordinary reference law in §4 the expectation of a product over any subcollection is at most one. This uses OS (1) on twice as many distinct faces as the total spatial count, split between the two replicas when necessary. The factor 8 per spatial face pays both endpoints.

Take \(M=s/h_*>0\). As in §4 the secant bound gives
\[
  E_\nu \exp\big(M^{-1}\textstyle\sum_i Y_i\big)
           \le \exp\big(h_*+(e-1)s/M\big).
\]
The signed squared law is invariant under common spatial translations. Jensen therefore gives \(E_\nu Y_R\le Mh_*/s+e-1=e\). In (3) replace the product ratio by \(Y_R/(Y_R\circ\tau)\), which is legitimate for any positive weight. The reciprocal of the minimum is bounded by the sum of the two reciprocals. Average the exponential reciprocal over the transition gauges in reverse order. It gives \(8^r J_0(t/2)^{2r}\), while the constant term is \(M^{-1}\). Thus
\[
        \|\Pi_-A_J\|_2^2/\|L\|_2^2
                \le (\zeta e/2)\big[8^r J_0(t/2)^{2r}+h_*/s\big].
\]
This proves (8). In particular the cap does not introduce a factor exponential in r in front of the exceptional term.
