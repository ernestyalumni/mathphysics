# YM-SEED71qub. Ambient and angular increments without a site-count factor

## Result

In the common temporal frame of SEED60 on the ordinary periodic four-dimensional Wilson lattice, take any time length through the full period. Assume each transverse edge used below has **distinct endpoints**. This holds on the SEED71 torus. Write \(X=Y_{t,e},\, Y=Y_{t+1,e}\) including the full projected closing step. Form the real vector D by stacking the following channels on each edge and step.
\[
      X-Y,\qquad
      \operatorname{Im}(Y X^{-1}),\qquad
      \operatorname{Im}(X^{-1} Y).
\]
For a numerical constant C independent of the number of sites, edges, steps, periods and \(\beta>0\),
\[
     E e^{u\cdot D}\le\exp(C|u|^2/(2\beta)),\qquad
     E e^{\lambda |A D|^2}
       \le\det(I-2C\lambda A A^*/\beta)^{-1/2}                    \tag{1}
\]
for deterministic u and A, \(0\le 2C\lambda\|A\|^2<\beta,\ \lambda\ge0\). In particular
\[
          \|\,|A D|^2\,\|_p
             \le C'\beta^{-1}(\|A\|_{\rm HS}^2+p\|A\|^2)
                   \quad(p\ge1).                                 \tag{2}
\]
For interval sums and differences of interval sums take the actual signed coefficients at each crossing. Estimate (2) bounds a single normalized linear functional uniformly over all its support sizes.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED60 and SEED71qu. This uses the expansion suggested by the author-side reader of SEED71qu. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R330-straight-shift SEED60-rotation SEED71qu-visible-witnesses
do
    git show e57882c9d:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Centering on a matching

SEED71qu (3) already proves (1)'s first estimate for the second channel. Reverse every transverse link for the third. This exchanges tail and head and replaces the second channel by \(\operatorname{Im}(Y^{-1}X)=-\operatorname{Im}(X^{-1}Y)\). The proof permits this orientation change since the electric kernel uses quaternion distances, and the magnetic product is expressed on the corresponding oriented links.

For the first channel split the spatial edge list into a fixed number of matchings, using the same colors at all times. A transverse vertex has degree at most six with multiplicities, so greedy coloring needs at most eleven colors. Edges in a matching have disjoint pairs of endpoints.

At a fixed matching put \(A_e=\sum_t u_{t,e}\cdot (Y_{t,e}-Y_{t+1,e})\) and \(a_e=\sum_t|u_{t,e}|^2/\beta>0\), dropping zero sources. Rotate all tails of this matching by independent Haar gauges constant in the common frame. These preserve the law, including the common closing transport. The heads stay fixed. At fixed original field the rotated \(A_e^g\) use independent gauges, each with a symmetric distribution by the site center. Thus
\[
  E e^{\sum_e A_e}=E\prod_e f_e(1),\qquad
            f_e(l)=E_g\cosh(l A_e^g).
\]
Put \(l_e=\max(1,a_e^{-1/2})\). The power series gives \(0\le f_e(1)-1\le l_e^{-2}f_e(l_e)\). Expand in subsets of the nonnegative differences. For an active subset T, integrate the independent rotations by common-frame invariance and use SEED60 (2) at \(\theta=1/8\). The scaled inputs mark just \(2|T|\) sites. This gives
\[
 E e^{\sum_e A_e}
 \le \prod_e [1+H_{1/8}^2\min(1,a_e)
                      \exp(\exp(1)\max(1,a_e)/2)]
 \le \exp(C_1\sum_e a_e).
\]
Taking logs separately below and above \(a_e=1\) proves the last bound. Hölder over the at most eleven matchings and two angular channels gives the first part of (1). The channels may use the same edges.

### 2. Quadratic measurements

Average the first inequality of (1) with \(u=\sqrt{2\lambda}\,A^*g\) for an independent real standard Gaussian g. Its quadratic integral proves the determinant bound. For \(A\ne0\) take \(\lambda=\beta/(4C\|A\|^2)\). Then the logarithm of the determinant bound is at most \(2C\lambda\|A\|_{\rm HS}^2/\beta\) by \(-\log(1-v)\le2v\) for \(v\le1/2\). The upper tail above \(2C\|A\|_{\rm HS}^2/\beta\) by t is bounded by \(e^{-\lambda t}\). Integrating this tail gives (2), also trivial for \(A=0\).

## Not done / not checked

**GAP:** The coefficients must be deterministic in the common frame. No conditioning on a noisy shell or on a latent score direction is supplied. Neither a signed information estimate at the full shell nor a continuum gap follows.

## Resume here

For any proposed use with random coefficients first check whether a deterministic family suffices. If a selection is required, its likelihood or size must be paid.
