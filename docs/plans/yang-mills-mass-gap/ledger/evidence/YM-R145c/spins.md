# YM-R145c | A transient second singular value in an artificial spin family

This example concerns one spatial spin with a growing number of states and counting measure. It has **no** spatial plaquette action or gauge constraint. The tests of `notes/YM-R145c-matched-cuts.md` apply verbatim to its finite positive kernels. The example shows why rotating a prescribed path can be insufficient even when the physical length of the matrix chain grows and the coupling is logarithmic. Here every statement about cost refers solely to this matrix model.

## 1. The family and its ordinary cost

Let \(m=4k+2\to\infty\), \(B=\{1,\ldots,m\}\) and introduce one extra state labeled \(0\). In this appendix \(B\) is a set of states. Put
\[
  r=(2/m)^{2/m},\qquad w_0=1,\quad w_i=\sqrt r\ (i\in B),\qquad
  \beta=32\log m .
\]
Take mutually orthogonal unit vectors \(e_0,e_*,e_1,\ldots,e_m\). Let \(v_0=e_0\), \(v_i=\sqrt{7/8}\,e_*+\sqrt{1/8}\,e_i\) on \(B\). Use
\[
 (T_s)_{ij}=w_i w_j\exp[-s\beta(1-v_i\cdot v_j)],\qquad T=T_1 .
 \tag{S1}
\]
This has positive entries and is positive semidefinite by the exponential series for the Gram factor. With \(t=m^{-4s}\) the diagonal entries are \(1,r,\ldots,r\), the off-diagonal entries within \(B\) are \(rt\), and those between \(0\) and \(B\) are \(\sqrt r\,t^8\). The factor at \(s=0\) is \(w w^\top\) of rank one. The two ordinary chain partition functions use the same \(T\) at powers \(m\) and \(2m\).

Write \(\Delta=\operatorname{diag}(1,r,\ldots,r)\). The maximum absolute row sum gives \(\|T-\Delta\|_{\rm op}=O(m^{-3})\). Thus the eigenvalues of \(T\) are \(1+O(m^{-3})\) and \(m\) values \(r+O(m^{-3})\), by the Rayleigh min-max bounds. Since \(r\to1\), the relative errors after either power are \(O(m^{-2})\) uniformly. Using \(r^m=4/m^2\),
\[
 \operatorname{Tr}T^m=1+4/m+O(m^{-2}),\qquad
 \operatorname{Tr}T^{2m}=1+O(m^{-2}),\qquad
 K_m=2\log\operatorname{Tr}T^m-\log\operatorname{Tr}T^{2m}
                       =8/m+O(m^{-2}).                             \tag{S2}
\]
The elementary telescoping bound on powers gives
\[
 \|T^j-\Delta^j\|_{\rm op}
       \le j\|T-\Delta\|_{\rm op}(1+O(m^{-3}))^{j-1}
       =O(m^{-2})\quad(1\le j\le m),
 \tag{S3}
\]
with the parenthesis interpreted as \(1+C m^{-3}\) for a fixed upper bound constant \(C\).

## 2. No rotation of the original path succeeds at the small threshold

Use gaps \(a=b=2k\), so \(X_s=T^k T_s T^k\), and set \(n_s=X_s/\|X_s\|_2\). At
\[
                           s_*=\frac{\log 2}{4\log m}
\]
we have \(t=1/2\). By (S3) and \(\|T_{s_*}\|_2\le m+1\), replacing both flanking powers by \(\Delta^k\) costs \(O(m^{-1})\) **in Hilbert–Schmidt norm**. The resulting matrix on the span of the state \(0\) and the normalized sum over \(B\), and on the complementary subspace, is
\[
        \begin{pmatrix}1&\sqrt2/256\\ \sqrt2/256&1+1/m\end{pmatrix}
                   \ \oplus\ \frac1m I_{m-1}.
\]
Indeed \(r^{2k+1}=2/m\). The complementary block has Hilbert–Schmidt norm tending to zero. Writing \(\xi=\sqrt2/256\), norm continuity gives
\[
             \|n_{s_*}\|_{\rm op}\ \longrightarrow\
              \frac{1+\xi}{\sqrt{2(1+\xi^2)}}<\frac34 .
\]
For any left and right orthogonal rotations depending on \(s\), the unit starting vector is rank one and its inner product with the rotated vector at \(s_*\) is at most \(\|n_{s_*}\|_{\rm op}\). Thus even the **first segment** of the rotated path has length at least \(\arccos(3/4)\) for all sufficiently large \(m\). The same lower bound holds for an infimum of such lengths, including the regularized limit in (6) of YM-R145b. It exceeds the angular allowance \(\arccos(e^{-1/180})\) at \(q=1/45\). This is an obstruction to that particular family of length tests. Equation (S2) shows the cost itself is small.

## 3. Match one cut statistic

Now use the single feature
\[
                          f(x,y)=\mathbf1_{x\in B}+\mathbf1_{y\in B}.
\]
The matched tilt multiplies the rows and columns indexed by \(B\) by the same factor \(z=e^{\theta(s)}>0\). By symmetry, the cut probability of \(B\) on **each** side equals its value at \(s=1\),
\[
                  p=1-\frac{(T^m)_{00}}{\operatorname{Tr}T^m}
                        =4/m+O(m^{-2}).
\]
The expression for the probability follows by summing the squared entries of the endpoint \(T^{m/2}/\sqrt{\operatorname{Tr}T^m}\) in the row labeled \(0\). The expansion uses (S2) and (S3). In particular this statistic is an ordinary period-\(m\) expectation, independent of the doubled partition function. We use \(0<p<1/2\) from now on.

Symmetry under permutations of \(B\) puts \(X_s\) in the form
\[
              \begin{pmatrix} A& B_1\\ B_1&C_1\end{pmatrix}
                       \oplus D I_{m-1}
\]
in the fixed basis of §2. Here \(A,B_1,C_1>0,\ D\ge0\), by entrywise positivity on the original basis and positive semidefiniteness. All four quantities are polynomials in \(t\) of degree at most eight, since only the middle factor depends on \(s\). Represent the unit normalized tilted matrix in four coordinates by
\[
       (x,y,u,v)=\frac{(A,z B_1,z^2 C_1,z^2\sqrt{m-1}\,D)}
                            {\sqrt{A^2+2z^2B_1^2+z^4(C_1^2+(m-1)D^2)}} .
\]
The squared norm is \(x^2+2y^2+u^2+v^2\). These letters are scalar coordinates in the rest of this appendix. The marginal condition and normalization give
\[
    x=\sqrt{1-p-y^2},\qquad
    R=\sqrt{u^2+v^2}=\sqrt{p-y^2},\qquad
    (u,v)=R(\cos\alpha,\sin\alpha).
 \tag{S4}
\]
In particular \(0<y<\sqrt p\). We next control total variation, since small departure from a single vector does not by itself bound length.

## 4. A degree bound controls the length

The following two expressions are independent of the unknown tilt:
\[
  \frac{y^4}{(1-p-y^2)(p-y^2)}
       =\frac{B_1^4}{A^2(C_1^2+(m-1)D^2)},\qquad
  \tan\alpha=\frac{\sqrt{m-1}\,D}{C_1}.
 \tag{S5}
\]
The first left side is strictly increasing on \(0<y<\sqrt p\). The right side is a rational function of \(t\) with numerator and denominator degrees at most 32 and no pole on the parameter interval. Its derivative either vanishes identically or has at most 63 roots there. Thus \(y\) is monotone on at most 64 intervals, since \(t\) is monotone in \(s\). The same holds for \(x,R\) by (S4). Each of the latter two varies by at most \(\sqrt p\) per interval. For \(x\), use \(|\sqrt a-\sqrt b|\le\sqrt{|a-b|}\) for nonnegative inputs. Likewise the angle \(\alpha\in[0,\pi/2)\) has at most 16 monotone intervals using the degree-eight ratio. Its total variation is at most \(8\pi\). Constant cases obey the same bounds.

Consequently the Hilbert–Schmidt length of the matched curve is at most
\[
   \int_0^1 \big(|x'|+\sqrt2\,|y'|+|R'|+R|\alpha'|\big)\,ds
         \ \le\ \big(64(2+\sqrt2)+8\pi\big)\sqrt p=O(m^{-1/2}).
\]
It eventually passes (5) of the main note for any fixed \(q>0\). With \(C_*=64(2+\sqrt2)+8\pi\), the corresponding cost bound \(-4\log\cos(\text{length})\) is at most \((8C_*^2+o(1))/m\). This has the order of (S2) with a much larger, unoptimized constant. The estimates for the matched curve need the period-\(m\) marginal bound and the explicit degree structure only. They never use a hypothesis about the sign or smallness of \(K_m\).

Even in this example the fitted covariance has no uniform positive lower bound. Each of the two indicators has variance \(p(1-p)\), so Cauchy gives \(\operatorname{Var}(f)\le4p(1-p)=O(m^{-1})\) uniformly along the curve. The scalar inverse variance can grow without bound. The total-variation proof does not use a uniform inverse or a pointwise bound on the parameter derivative.

This establishes a distinction between the two kinds of path in one synthetic family. The degree bound, site degeneracy and uniform permutation symmetry in (S5) are features of that family. No such reduction has been obtained on a Wilson torus.
