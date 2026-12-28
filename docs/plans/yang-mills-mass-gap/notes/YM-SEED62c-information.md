# YM-SEED62c. The information in one unselected Wilson component

## Result

Keep SEED62's ordinary SU(2) Wilson torus of sides \(4s,8s,8s,8s\), the time-first frame and the single real component \(H=H_n\) of the SEED51 time-zero spatial probe. Let \(\lambda=\mu_d\) be its law given the entire raw exterior \(\mathcal H_d\) and \(\mu\) its ordinary law. Write
\[
 \begin{split}
 &L=\lfloor\beta^{1/12}\rfloor^2,\quad L\le d\le s,\quad
  T=\min(s,\lfloor\beta^{1/4}\rfloor),\quad R_0\le R\le L^{1/4},\\
 &\delta=\beta^{-1/2},\quad b=\delta R^4,\quad
          \tau=\delta^2R^5/T,\quad \sigma=\tau/R,\quad
          Z=\delta^2\mathcal C_d\mathcal U_n,\\
 &c=c_R,\quad G=N(0,c),\qquad j(x)=(x^2-c)/(2c^2).
 \end{split}
\]
The exterior contains all links anchored at periodic maximum distance at least d. The same conditional square as in SEED61b is used. Take sufficiently large fixed \(R_0\) and sufficiently large coupling. For \(2\le p\le C_0\sqrt T\) with fixed \(C_0\), I obtain
\[
 \boxed{\begin{split}
 \left\|\left(\int
   \frac{(d\lambda-d\mu-Zj\,d\mu)^2}{d\lambda+d\mu}
       \right)^{1/2}\right\|_{L^p}&\le C\sigma,\\
 \left\|D_{\rm KL}(\lambda\Vert\mu)-\frac{Z^2}{4c^2}\right\|_{L^p}
                                                   &\le C\tau\sigma .
 \end{split}}                                                       \tag{1}
\]
The integral in the first line uses densities against any common dominating measure. Outer norms use the true exterior law. Logs are natural. In particular
\[
 I(H;\mathcal H_d)=\frac{E Z^2}{4c^2}+O(\tau\sigma)\le C\tau^2 .   \tag{2}
\]
This gives an upper bound even if the prediction of the common square is small. Section 5 gives a chain bound for a separated list under the unselected law.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED61 through SEED62b and their inputs. Author-side readers checked the Gaussian operator bounds, the absorption and the mixed product interpolation. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8b-growing SEED51-prediction SEED61-conditional-moments SEED61b-tilted-response SEED62-even-tests SEED62b-posterior
do
    git show f4337586e:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Compare events up to a small absolute error

Use \(O_p(a)\) in this note to mean **norm** at most \(C a\) in every indicated \(L^p\), allowing any fixed increase of \(C_0\). The mixed bound \(O_*(a)\) from SEED61b controls every fixed inner conditional moment in this sense. Keep its notation for the scores. In particular
\[
 H-Z_P=B'=O_*(b),\qquad PH=c+\Omega',\quad
          \Omega'=O_*(\delta^2R^4),\qquad H=O_*(1)
\]
by SEED62 §1. Here P is the parallel derivative of smaller support, and \(Z_P\) its score, distinct from Z.

Use the Gaussian equation \(xu-cu'=f-Gf\), \(u=\mathscr S f\) of SEED62 §2. For \(1<q\le\infty\),
\[
   \|\mathscr S f\|_{q,G}+\|x\mathscr S f\|_{q,G}
                  +\|(\mathscr S f)'\|_{q,G}\le C_q\|f\|_{q,G}.    \tag{3}
\]
For positive x conjugate the upper-tail formula for \(x\mathscr S f\) by the \(1/q\) power of the Gaussian density. On centered input the kernel against Lebesgue measure is
\[
       \frac{x}{c}{\bf1}_{y\ge x>0}
                  \exp(-(y^2-x^2)/(2c q')),\qquad q'=q/(q-1).
\]
Its column integral is at most \(q'\) and its row integral is bounded by the same number on replacing x in front by y. Hölder in the row and integration in the column prove the claim for this part. Use the lower tail by centering on the other half. For \(|x|\le1\) the formula for u itself uses a bounded prefactor and the first Gaussian norm of the input. The equation supplies the derivative. Use \(q'=1\) at infinity. All constants use the compact range of c in SEED8b (8).

For either \(\pi=\lambda\) or \(\pi=\mu\), integrating the equation with the second score gives
\[
 |(\pi-G)f|
 \le bY \left[\pi\left(|\mathscr S f|^q+|(\mathscr S f)'|^q\right)
                                                        \right]^{1/q} . \tag{4}
\]
Here take \(q=32/31\), and \(Y\ge1\) common to both inequalities with \(Y=O_p(1)\). Indeed before Hölder the two terms are the appropriate expectations of \(B'u(H)\) and \(\Omega'u'(H)\). Use their conditional and ordinary order-32 norms divided by b in Y. Conditional integration is valid on each finite-volume interior with the exterior fixed. One may use a common version on which it holds for all smooth tests by the explicit positive Wilson density.

For \(0\le f\le1\) define
\[
 \epsilon=(C_1 bY)^{32},\qquad
 U_\pi=\sup_{0\le f\le1}\frac{\pi f}{G f+\epsilon}.
\]
Take the supremum over Borel functions. It is finite for every fixed positive \(\epsilon\). For smooth f the function inside the right expectation of (4) has supremum at most C and Gaussian integral at most \(C Gf\) by both endpoints needed in (3). Therefore
\[
         |(\pi-G)f|\le C bY\, U_\pi^{1/q}(G f+\epsilon)^{1/q}.
\]
This last inequality passes to Borel f by bounded approximation in \(L^1(\pi+G)\). Taking the supremum after division gives \(U_\pi\le 1+\tfrac14 U_\pi^{1/q}\) for sufficiently large fixed \(C_1\), whence \(U_\pi\le4/3\). Returning to the last inequality gives, for all Borel sets E,
\[
 \boxed{\displaystyle
   \tfrac12G(E)-\epsilon\le\pi(E)\le\tfrac32G(E)+\epsilon,\qquad
                       \epsilon=O_p(b^{32}).}                      \tag{5}
\]
The same \(\epsilon\) works simultaneously, including sets chosen using the exterior. In particular \((\pi-2G)_+\le\pi\) has mass at most \(\epsilon\), and \((G-2\mu)_+\le G\) has mass at most \(2\epsilon\). No density lower bound on every point is implied.

### 2. Charge a Gaussian test norm in the signed calculation

For a fixed integer \(m\ge0\) use \(|f(x)|\le(1+|x|)^m\) and put \(u_f=\|f\|_{2,G}\). We claim the simultaneous estimate
\[
 \boxed{\displaystyle
       |(\lambda-\mu)f-Z G(jf)|\le A_1 u_f + A_2,\qquad
       A_1=O_p(\sigma),\quad A_2=O_p(\sigma b^8).}                  \tag{6}
\]
The nonnegative exterior envelopes \(A_1,A_2\) are common to the whole class. In particular the \(u_f\) factor stays inside the random bound. Taking an ordinary variation estimate and then optimizing a test would lose it.

Here are the details of the change to SEED62. Start with smooth even f. Every test g used there is made by a bounded number of operations \(\mathscr S,\ \partial_x\mathscr S\), multiplication by x, scalar multiplication by bounded constants, and Gaussian averaging. Each has a fixed polynomial envelope. Each has
\[
                              \|g\|_{4/3,G}\le C_m u_f .
\]
Indeed (3) preserves each exponent above one. At each multiplication use Hölder with a sufficiently large fixed Gaussian moment of x so the finite chain descends from 2 to at worst \(4/3\). In SEED62 (7)–(10) a pair can introduce one x in the one-factor test, which can introduce another x in the preliminary even test. There are no iterated derivatives of the input. Scalar Gaussian means obey the same bound. In (4) of SEED62 the particular test \(v_s=\mathscr S^2 f\) also keeps \(\|v_s\|_{2,G}\le C u_f\).

For \(\pi=\lambda,\mu\) and either \(r=4/3\) or \(r=2\) when the corresponding Gaussian bound holds, (5) yields
\[
 \|g\|_{r,\pi}\le C_m u_f + E_m,\qquad E_m=O_p(b^8).               \tag{7}
\]
To check this, integrate the r-th power on \(2G\) and the positive excess. On the excess use its mass to the power \(1/(2r)\) after taking the root, times the \(2r\)-norm of the polynomial envelope under \(\pi\). This uses \(H=O_*(1)\) and \(32/(2r)\ge8\). The maximum over the two laws and finite polynomial envelopes still has the stated moment bounds.

In the absolute estimate SEED62 (2), use Hölder with coefficient in conditional or ordinary fourth norm and test in \(4/3\) from (7). A coefficient \(O_*(a)\) thus contributes at most \(Y_1 u_f+Y_2\), with \(Y_1=O_p(a),\ Y_2=O_p(a b^8)\). These two bounds add over deterministic absolute coefficient sums. They also apply to every error from differentiating a coefficient, since the test derivative is either eliminated by the tangential formula or is the first derivative of a Stein solution. More explicitly the following steps retain both bounds with the listed value of a.

* The preliminary SEED62 (4)–(5) uses \(a=b^2\) on any even test in the chain. The tangential cutoff identity (7) there has coefficient error \(a=1/(RT)\), including the omitted region.
* The odd single residual in (9) there uses the even preliminary bound, \(B'V=O_*(b/\sqrt T)\), the \(O_*(\delta LR)\) derivative error and \(V\Omega'\). Its full price is \(a=1/(RT)\). Adding the score back uses the even test multiplied by x. The pair uses the same two replacements with price \(a=1/T\). The triple on \(\mathscr S f\) uses the pair on \((\mathscr S f)'\) and the one-factor estimate, at \(a=1/(RT)\).
* The cubic, both quadratics, their remainders, \(J\mathcal D,J\Omega'\) and \(WW'\) therefore keep price \(a=\sigma\) by SEED62 §4. In the two-color square use the mixed derivative errors on \(v_s,v_s'\), the preliminary estimate for the double contraction, and the actual coefficient bounds for the zero- and single-contraction errors in SEED61b (9)–(10). Their summed price is \(a=\sigma\). The last use of SEED62 (9) on two perpendicular residuals keeps \(a=1/(RT)\) before multiplication by the fixed matrix of norm \(O(\delta^2 R^5)\). This leaves \(Z G(j f)\) with its original sign.

One product needs a different allocation. In the term \((W+W')Qv_s(H)\), keeping \(v_s\) in second norm leaves too little room for the original conditional Cauchy estimate on Q. Interpolate SEED61b (12) with \(Q=O_*(b)\) to get
\[
      \|Q\|_{p;16/7}\le \|Q\|_{p;2}^{5/6}\|Q\|_{p;8}^{1/6}
                   \le C b R^{-25/12}.
\]
Indeed the second inner norm costs \(C\delta R^{3/2}=CbR^{-5/2}\), with outer orders enlarged if needed. Apply Hölder at \(16,16/7,2\) for \(W+W',Q,v_s(H)\). The first two factors together cost \(Cb^3R^{-25/12}\) in outer norm by fixed enlargements. This fits since
\[
                  \frac{b^3R^{-25/12}}{\sigma}
                    =\delta R^{71/12} T\le C L^{-1/48}.
\]
Use (7) at \(r=2\) for the last factor. This proves (6) for smooth even f. Symmetry under root gauge rotations extends it to smooth f. Bounded approximation on compact intervals and then truncation extend it pointwise for each exterior to the full polynomial class, since the envelopes are common and all the measures have the needed moments. Equivalently use a countable dense family of compact tests as in SEED62 §5 before approximation.

### 3. Put the true marginal in the signed term

For the same f, application of (4) with \(\pi=\mu\) to \(j f\), or its proof by linearity, gives
\[
                  |(\mu-G)(j f)|\le Y_3 u_f+Y_4,\qquad
                     Y_3=O_p(b),\quad Y_4=O_p(b^9).
\]
Indeed the two Stein tests of \(j f\) satisfy (7) at \(4/3\), using the Gaussian moments of the quadratic j. The fixed coefficient norms in (4) at 32 more than suffice for the required fourth norms. Use smooth approximation for the input if necessary. Since \(Z=O_p(\tau)\) and \(\tau b\le C\sigma\), (6) therefore holds with \(G(jf)\) replaced by \(\mu(jf)\) and the same orders on the two envelopes.

For a fixed exterior write
\[
   \omega=\lambda+\mu,\qquad
   F=\frac{d(\lambda-\mu-Z j\mu)}{d\omega},\qquad
                        A_*=\|F\|_{2,\omega}.
\]
Choose a version zero off the support in the measure-theoretic sense, with \(|F(x)|\le C(1+|Z|)(1+|x|)^2\) everywhere. By the reverse comparison following (5),
\[
           \|F\|_{2,G}\le \sqrt2 A_*+ C(1+|Z|)\epsilon^{1/4}.
\]
Use the Gaussian fourth moment of the polynomial envelope against the excess. Test the just-proved bound with \(F/[C(1+|Z|)]\) at \(m=2\). The left side before division is exactly \(A_*^2\). Thus
\[
            A_*^2\le Y_5 A_*+Y_6,\qquad
            Y_5=O_p(\sigma),\qquad Y_6=O_p(\sigma b^8).
\]
This is a pointwise inequality with nonnegative random coefficients. The root bound gives \(A_*=O_p(\sigma)\), since \(b\le L^{-2}\) and \(\sigma\ge c_1 L^{-15/2}\). This proves the first line of (1). The quadratic signed correction uses the true marginal even where G and \(\mu\) have different supports. In particular the ordinary triangular discrimination is \(O_p(\tau^2)\) by the triangle inequality and the bounded fourth moment of H.

### 4. Entropy pays the exceptional readings

At fixed regulator \(\lambda\) and \(\mu\) are equivalent. A rough but sufficient deterministic bound for the density ratio \(l=d\lambda/d\mu\) is
\[
                            |\log l|\le C\beta R^3.                \tag{8}
\]
Indeed H reads only time-zero spatial links in a lifted cube of radius \(O(R)\), including the canonical paths. Choose that full list, of size at most \(CR^3\), strictly interior to d. Given all remaining links the action terms touching the list oscillate by at most \(12\) times its size, by six plaquettes per link and the range of \(1-\operatorname{Re}U\). Thus the conditional density relative to the product Haar law on the list lies between \(e^{-C\beta R^3}\) and \(e^{C\beta R^3}\). Mixing this conditional law with or without the exterior fixed preserves the bounds, and applying the same map H gives (8) after enlarging C. This avoids any assumption about a Lebesgue density at an endpoint of the support.

On \(B=\{l>8\}\), (5) gives
\[
       \lambda(B)\le 3\mu(B)+4\epsilon
                       \le 3\lambda(B)/8+4\epsilon .
\]
In particular both masses are \(O(\epsilon)\) pointwise. For the nonnegative integrand \(\psi(l)=l\log l-l+1\) the integral over B against \(\mu\) is \(O((1+\beta R^3)\epsilon)\) by (8). Its outer norm is \(O(\tau\sigma)\), using \(b\le L^{-2},\ \beta\le C L^6,\ R\le L^{1/4}\) and \(\tau\sigma\ge c_2 L^{-15}\). This is the only use of the large log-ratio price.

Off B write \(r=l-1\), so \(|r|\le7\). Since \(1+l\le9\) there, the first line of (1) gives the pointwise bound
\[
                \int_{B^c}|r-Zj|^2\,d\mu\le 9 A_*^2 .
\]
Consequently
\[
 \begin{split}
 \left|\int_{B^c}r^2\,d\mu-Z^2\mu(j^2)\right|
           &\le C(A_*^2+|Z|A_*+Z^2\sqrt\epsilon),\\
 \int_{B^c}|r|^3\,d\mu&\le C(A_*^2+|Z|^3).
 \end{split}
\]
Use \(\mu(j^4)\le C\) for the missing set. For the cubic split according to \(|r|\le2|Zj|\) or \(|r|>2|Zj|\). In the latter region use bounded r and \(|r|\le2|r-Zj|\). The bound \(|\psi(1+r)-r^2/2|\le C|r|^3\) holds on the whole compact interval \([-1,7]\) by continuity at the lower endpoint. Finally
\[
                   \mu(j^2)=G(j^2)+O(b)=1/(2c^2)+O(b)
\]
by (4) on the fixed polynomial and the uniform moments. All errors in replacing the entropy by \(Z^2/(4c^2)\) are \(O_p(\tau\sigma)\), since \(A_*=O_p(\sigma)\), \(Z=O_p(\tau)\), and \(R b+R\tau\le C\). This proves the second line of (1) and then (2) by averaging. No lower estimate on \(E Z^2\) is used.

### 5. A separated list and the limits of the result

For translated probes \(H_1,\ldots,H_N\) on the same torus, let Y be any reading such that for each i the **joint** reading \((Y,H_1,\ldots,H_{i-1})\) is measurable in that probe's exterior \(\mathcal H_{d_i}^{(i)}\), with \(L\le d_i\le s\). One sufficient geometry for equal R is a grid with periodic maximum separation at least \(L+C_{\psi}R+10\), where \(C_\psi R+10\) bounds every path and face anchor offset. Use \(d_i=L\) and Y supported outside all those radius-L interiors. The chain rule and data processing give
\[
 \begin{split}
 I((H_1,\ldots,H_N);Y)
    &+\sum_{i=1}^N I(H_i;H_{<i})\\
    &=\sum_{i=1}^N I(H_i;Y,H_{<i})
      \le\sum_{i=1}^N I(H_i;\mathcal H_{d_i}^{(i)})
      \le C N\tau^2 .                                             \tag{9}
 \end{split}
\]
This also prices the dependence within the list. Postprocessing the entire list by an arbitrary measurable statistic cannot increase its information about Y. In particular, in the ordinary versus independent-copy label experiment of SEED4, replace the inner reading by this list and use admissible outer data Y. The mean squared posterior sign for the resulting experiment is at most \(2 I((H_i)_i;Y)\). Indeed conditional on two independent outer readings, the fair label information is the Jensen–Shannon divergence of the two conditional list laws. Comparing each with the ordinary list law instead of their mixture increases the mean KL by the mixture's divergence from that law. The binary KL to the fair law dominates half the squared posterior sign. These comparisons hold for the specified restricted experiment.

For example take \(T\asymp M^3,\ R\asymp M^{1/4}\) with \(M=\lfloor\beta^{1/12}\rfloor\). Then \(\tau^2\asymp M^{-55/2}\) and \(N\asymp M^{27}\) gives \(O(M^{-1/2})\) in (9) whenever the separated geometry fits. Such a cubical list with spacing \(2L\) needs spatial extent of order \(M^{11}\). This is a sparser placement than the illustrative grid in SEED59b. No independence, ergodic limit or extrapolation from a small torus is assumed.

## Not done / not checked

**GAP:** The signed quadratic response may be smaller than its upper price. The denominator in (1) is the sum of the measures. A uniform normalized operator bound for arbitrarily rare test sets would need more. A second component at the same center is generally outside the chain hypothesis. Increasing the number of probes still costs volume, and a complete physical face contains much more than a separated list. The unobserved interface, corner, operator errors and both spectral tails remain for the full selector. Use the actual \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) and coupling, cutoff first at fixed outer index and then the same outer returns. There is no first-mask or continuum gap conclusion here.

## Resume here

For the full three-vector at one center, rotating a Lipschitz test down to a scalar costs one radial derivative. To reach information, test whether a second parallel integration by parts can pay this derivative on the actual face law, with the complement of the good derivative event retained.
