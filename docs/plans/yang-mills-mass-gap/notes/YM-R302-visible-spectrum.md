# YM-R302 | Counting only the low energies visible at one slice

## Result

Consider the equilibrium heat of the ordinary fundamental \(SU(2)\) Wilson ring used in YM-R300. Keep the same unpinned law, all original unit round link metrics and the site-invariant sector. Normalize the nonnegative generator \(\mathcal L\) by the form \(\int |df|^2d\mu\). For the isometry \(J\) lifting functions of the spatial orbit at time zero let
\[
    P=(m^2/t)\mathcal L,\qquad
    N(R)={\rm Tr}_0\big(J^*{\bf1}_{P\le R}J\big),\qquad
    \Theta(x)={\rm Tr}_0\big(J^*e^{-x^2P}J\big).
\]
The subscript zero omits constants. Equivalently \(N(R)\) counts each full eigenvector up to dimensionless energy \(R\) with weight equal to the squared norm of its conditional expectation given the orbit. In particular the count need not be an integer.

Let \(m=LM\) on the admissible family, with one fixed \(L\) in the fine-mesh limit. Suppose for every fixed \(R\ge1\)
\[
           \lim_{L\to\infty}\limsup_{M\to\infty} N(R)=0.             \tag{1}
\]
Take a **common** family containing all sufficiently large eligible multipliers and all sufficiently fine meshes at each such multiplier. Write
\[
        w_j=\sup_{\text{family},\,R\ge 2^j}
             \sqrt{\frac{\log(1+N(R))}{R}}\qquad(j\ge0).
\]
A sufficient growth condition is
\[
                         \boxed{\ \sum_{j\ge0}w_j<\infty.\ }         \tag{2}
\]
Then the integrated return criterion YM-R301 (2) holds. In particular a common bound
\[
            \log(1+N(R))\le \frac{C R}{(\log(2+R))^p}\quad(R\ge1)
                       \qquad\text{with }p>2                       \tag{3}
\]
suffices with (1). Any common power bound \(C R^\alpha\), \(0<\alpha<1\), is also enough. These are conditions on the spectral distribution of the actual field dynamics. The transfer spectrum defining the target is not substituted for the heat spectrum in them.

Section 2 proves that (2) is equivalent to integrability of the pointwise supremum of a particular trace envelope. Section 4 shows that \(p=2\) in (3) is insufficient in general even for the return integral, under (1). Neither necessity statement is claimed for a Wilson trace hit.

## Labels

**conjectured**. Paper calculation. Uses the definitions of YM-R300 and the sufficient finite profile test of YM-R301. Compare the static bound of YM-R293 (1). Examples with scalar coordinates and finite probability spaces are controls, not replacements for Wilson input. No measurement or formal replay.

## Evidence

### 1. From visible spectral mass to a return

The heat compressed to the spatial observation at time \(m^2 x^2/t\) has trace \(1+\Theta(x)\). The integral of its diagonal equals this trace by factoring through full heat at half the time and computing a squared Hilbert–Schmidt norm. At each observed orbit the diagonal is at least one since the conditional heat density has mean one. If \(F(x)\) denotes the mean log diagonal, as in YM-R301, then
\[
               0\le F(x)\le\log(1+\Theta(x)),\qquad
                \Theta(x)=\int_{(0,\infty)} e^{-x^2 R}\,dN(R).     \tag{4}
\]
The projected heat kernel is invariant separately under the site gauge actions at its two arguments. Conditioning on the raw slice and then averaging over its orbit therefore gives the same diagonal as conditioning directly on the orbit. The inequality uses Jensen after the individual logarithms. The equality is the spectral decomposition of the full heat. There is no semigroup assumption for the compressed operators. Restriction also to reflection about zero leaves \(N\) unchanged since the range of \(J\) is fixed by that reflection and the spectral projections commute with it.

For \(x>0\), if \(w_j\le x/\sqrt2\), the count above \(R_0=2^j\) satisfies \(N(R)\le\exp(x^2R/2)\). The tail in (4) is bounded by
\[
 \int_{(R_0,\infty)} e^{-x^2R}\,dN(R)
       \le \int_{R_0}^\infty x^2e^{-x^2R}N(R)\,dR
       \le 2e^{-x^2 R_0/2}.                                       \tag{5}
\]
The first inequality follows by integrating the exponential survival function for each atom and dropping a nonnegative subtraction. This estimate holds also for a positive spectral measure. If (2) holds, \(w_j\to0\). For each fixed \(x\) one can choose \(j\) arbitrarily large in (5). Below this cutoff the contribution is at most \(N(2^j)\). Hence (1) implies the iterated vanishing of \(\Theta(x)\) for each fixed \(x>0\). There is no requirement of a strictly positive common lower edge of the visible spectrum.

### 2. Exact integrability criterion for the trace envelope

For any fixed \(h>0\) put
\[
         G(x)=\sup_{\text{family}}\log(1+\log(1+\Theta(x))).
\]
The function is nonincreasing. We claim, with the above trace convention,
\[
              \int_0^h G(x)\,dx<\infty
                         \quad\Longleftrightarrow\quad (2).         \tag{6}
\]
In this equivalence (1) is not needed. If (2) holds, for given \(x>0\) take the least \(j\) with \(w_j\le x/\sqrt2\). Then \(\Theta(x)\le N(2^j)+2\) by (5). Therefore
\[
 G(x)\le \log(1+\log3+w_0^2\,2^j)
             \le C(w_0)+j\log 2 .
\]
Here \(C(w_0)=\log(1+\log3+w_0^2)\). The chosen index is the number of integers \(i\ge0\) with \(x<\sqrt2\,w_i\). Integrating this count gives at most \(\sqrt2\sum_i w_i\). This proves sufficiency, including the case of many very small positive projections.

Conversely, integrability implies \(G(x)<\infty\) at every positive \(x\le h\) by monotonicity. Since
\[
     \log(1+\Theta(x))\ge\log(1+N(R))-x^2 R,                        \tag{7}
\]
we have \(w_j^2\le x^2+2^{-j}(\exp(G(x))-1)\). This gives \(w_0<\infty\) and \(w_j\to0\). For every sufficiently large \(j\) with \(w_j\ge2^{-j/4}\) take a member of the family and \(R\ge2^j\) with \(\log(1+N(R))\ge R w_j^2/2\). On \(0<x\le w_j/2\), (7) gives
\[
          G(x)\ge\log(1+2^j w_j^2/4)\ge j(\log2)/4
\]
for \(j\ge8\). These intervals lie in \((0,h]\) eventually. The sum of their lengths is at most \(4\int_0^h G(x)\,dx/\log2\), since at each \(x\) the number of positive integers \(j\) with \(j\log2/4\le G(x)\) is bounded by \(4G(x)/\log2\). Each such length is \(w_j/2\), so the sum of the corresponding \(w_j\) is at most \(8\int_0^hG(x)\,dx/\log2\). The remaining large indices contribute at most \(\sum_j 2^{-j/4}\) to (2), proving necessity.

Combining (4)–(6) with (1) proves the result by cutting off \((0,\varepsilon)\) in the profile integral. In fact the upper limit of the part above \(\varepsilon\) vanishes by monotonicity and (1), and the rest is dominated by \(\int_0^\varepsilon G(x)dx\). This gives the required statement even though the lower endpoint depends on the mesh. With the initial price hypothesis \(\log(1+t)=o(m)\) and the one-step inequality of YM-R300, YM-R301 then gives the sufficient trace bound at a single fixed multiplier.

### 3. A static option and a Gaussian check

YM-R293 (1) supplies the further upper bound
\[
       N(R)\le\frac92 N_{\mathcal A}(8Rt/m^2)+\frac14 B(Rt/m^2).
                                                                    \tag{8}
\]
Here the minimizing energy uses the full extension norm and \(B\) is the sum of the capped squared singular values for the low hidden modes in that note. Bounds (1) and (2) for this right side would suffice. This separates a deterministic elliptic estimate from heat evolution, and retains the actual conditional score. Omitting the last term would require a new argument.

For a calibration take the periodic massive scalar on periods \((m,2m,2m,2m)\) with precision \(t(\Delta+(L/m)^2I)\) and gradient energy in Euclidean coordinates. On the centered space the dimensionless gap is \(L^2\). In real normal coordinates the full generator has Hermite energies \(\sum_k n_k a_k\), \(n_k=0,1,\ldots\), with
\[
        a_k=L^2+4m^2\sum_{i=0}^3\sin^2(\pi k_i/n_i^{\rm per})
                    \ge L^2+4|k|^2.
\]
Use centered frequency representatives and \(n_i^{\rm per}\) the corresponding side lengths. For \(L\ge1,\ 0<u\le1\), expansion of the log product gives
\[
 \log{\rm Tr}\,e^{-uP}
  \le\sum_{\ell\ge1}\frac{e^{-u\ell}}{\ell}
                     \left(1+\frac{\sqrt\pi}{2\sqrt{u\ell}}\right)^4
  \le C u^{-2}.
\]
Indeed the two necessary sums are \(-\log(1-e^{-u})\) and \(u^{-2}\sum_\ell\ell^{-3}\). The full count through \(R\ge1\), including its one constant, dominates \(1+N(R)\) and is at most \(e^{uR}{\rm Tr}\, e^{-uP}\). Hence
\(\log(1+N(R))\le uR+C u^{-2}\). Taking \(u=R^{-1/3}\) verifies (2) with exponent \(2/3\). The gap verifies (1).

To separate the two requirements, use instead scalar mass \(1/m\) for every \(L\). The same growth estimate holds. The constant spatial mode at the observed slice has a nonzero projection onto the full mode of energy one. Its squared projection is the ratio
\[
  \left[\sum_{j=0}^{m-1}
       (1+4m^2\sin^2(\pi j/m))^{-1}\right]^{-1},
\]
from the inverse precision of this spatial mode. It is bounded below by the reciprocal of \(\sum_{j\in\mathbb Z}(1+16j^2)^{-1}\). Thus (1) fails. This distinction concerns the heat input, not a proof of the one-step comparison in either scalar model.

### 4. A boundary example for logarithmic growth

Fix \(0<p\le2\). For each sufficiently large \(m\) put
\[
     R_m=\log m,\qquad b_m=R_m/(\log R_m)^p,\qquad
                  n_m=\lfloor e^{b_m}\rfloor .
\]
Use the uniform probability on \(n_m\) points, full observation and dimensionless generator \(P=R_m(I-\Pi)\), where \(\Pi\) averages over all points. This is reversible refresh dynamics. Its single positive eigenvalue has multiplicity \(n_m-1\). For any fixed cutoff (1) holds as \(m=LM\) grows. Bound (3) holds uniformly because \(R/(\log(2+R))^p\) is increasing for large \(R\) and \(\log n_m\le b_m\). Indeed \(n_m\ge2\) eventually and the ratio \((\log(2+R_m)/\log R_m)^p\) in the comparison is bounded. The diagonal is constant, so
\[
                F(x)=\log(1+(n_m-1)e^{-R_m x^2}).
\]
For \(0<x\le1/[2(\log R_m)^{p/2}]\), this is at least \(b_m/2\) eventually. The upper endpoint is eventually below the fixed \(h\) in YM-R301 and exceeds its lower cutoff \(h/J=O(1/\log m)\) by a factor tending to infinity. The normalized integral \(A_m\) is therefore bounded below by a positive constant times \((\log R_m)^{1-p/2}\). In particular it does not vanish at \(p=2\). This abstract example has no spatial transfer requirement and is not a local Wilson diffusion. It shows why estimates at every fixed cutoff do not on their own justify exchanging a limit and the profile integral.

## Not done / not checked

GAP: both the visible low-energy estimate and a common growth estimate for the Wilson field are open. Equivalence (6) concerns the supremum of a trace envelope. Passing through Jensen and taking this supremum can lose information about rare conditional fields. A Wilson solution could use a smaller cost. There is no physical seed or continuum mass-gap conclusion here.

## Resume here

Seek estimates on the conditional projections of low eigenmodes, or on both terms in (8). The weights can vanish even when entire sectors retain arbitrarily low energies. Independently test the high-energy growth required of any proposed upper bound.
