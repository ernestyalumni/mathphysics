# YM-SEED71qvzxpp. Measuring the excited weight by the error of a rank-one approximation

## Result

Use the ordinary positive SU(2) transfer T of PO on spatial side \(2m\), probability Haar, \(t=\beta\ge1\), \(V=(2m)^3\). Write \(\lambda=\|T\|\), \(U=T/\lambda\), \(Z_j=\operatorname{Tr}T^j\), \(M_j=\operatorname{Tr}U^j\), \(u_i=\lambda_i(T)/\lambda\) in descending order. The target is
\[
                    S_m=M_m-1=\sum_{i>1}u_i^m .
\]
All multiplicities are retained. In this note \(\|\cdot\|_2\) on an operator denotes Hilbert–Schmidt norm, \(\|\cdot\|_1\) trace norm, and unadorned operator norms are spectral.

Take \(a=\lfloor m/4\rfloor,\ r=m-4a,\ 2\le b\le c,\ 2c\le a\). Let \(0<\delta\le1/8\) be an inverse power of two. We construct a random finite-rank operator A by storing **one pair of short-cylinder sections per independent batch**. Its readout uses
\[
 Y=A^*T_*^r A,\qquad
 R=\left(\frac{\operatorname{Tr}Y}{\|Y\|}-1\right)^{1/2}.
\]
Here \(T_*=T\) in the ideal construction and is the precisely specified polynomial transfer of §4 for the finite evaluation. With probability at least \(7/8\),
\[
 \boxed{\quad ((1-\delta)R-\delta)_+\ \le\ \sqrt{S_m}\
                  \le\ (1+\delta)R+\delta .\quad}                  \tag{1}
\]
Here the operators and error estimates refer to the original Haar space. A finite-bit version returns an enclosing interval for the two expressions in (1). No value of \(\lambda\), long-ring start or long-cylinder oracle is needed. For example a certified upper endpoint at most \(\sqrt{.030}\) suffices for \(2\log M_m-\log M_{2m}\le2\log(1.030)<.061\). The interval can also exclude this sufficient test. The sufficient bound on \(S_m\) is stronger than the indicated bound on the thermal contrast.

For rational t the work, apart from polynomial factors in \(m,t,\operatorname{bits}(t),1/\delta\), is bounded by
\[
 \boxed{\quad
 \big[M_{2b}M_{2c}^{8+b/c}+ M_{2c}^{24}\big]\,
 \exp\{C c m^2\log(2+m(1+t)+\log(1/\delta))\}.
 \quad}                                                            \tag{2}
\]
It suffices to keep \(O(M_{2c}^8/\delta^2)\) pairs of sections. At fixed accuracy and polynomial input bit length, if \(\log m\asymp t,\ b=\lfloor t^\alpha\rfloor,\ c=b^2,\ 0<\alpha<1/26\), OL (1)–(2) give log work at most \((\pi^2/120+o(1))V/b^3\) while the log number of retained pairs is \(o(V/b^3)\). Section 6 discusses other choices.

**Conjectured** paper argument pending independent review. **Source-claims** are the usual R388 transfer and the explicitly identified polynomial Haar rule and positive kernel approximation of SEED71qvzx §§1–2. The particle calculation extends PO §§1–3. The rate on the physical sequence uses the short-time inputs separately. SEED71qvzx already gives deterministic intervals for the count and full spectrum. Here we ask how far the positive particle method can be pushed for a direct residual test, with an explicit leading coefficient in its cost bound. No passing physical value has been obtained.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 0cbdb0c88 "$N" | grep -E 'YM-(R388|SEED71qvzx(-|oh-|ol-|pl-|po-))'
~~~

## 1. A random row from a pinned point

Use PO's normalized notation for the proof,
\[
 d(x)^2=U^{2b}(x,x),\qquad d\mu(x)=d(x)^2 dx,\qquad
 K_j(x,y)=U^j(x,y)/(d(x)d(y)).
\]
These operators on \(L^2(\mu)\) are unitarily equivalent to \(U^j\), compose by adding lengths, and have norm one. Write \(D(x)=K_{2c}(x,x)\) and
\[
       p=1+\lfloor(a-2c)/b\rfloor,\qquad f=a-c-(p-1)b\in[c,c+b),
       \qquad L(z)=\sqrt{K_{2f}(z,z)} .
\]
Both D and L are strictly positive and \(\|L\|_{L^2(\mu)}^2=M_{2f}\).

Fix x. Start S particles there, using the resampling and empirical means in PO. The first of the p steps has length c with proposal and incremental weight
\[
              \frac{K_c(x,z)^2}{D(x)}\,d\mu(z),\qquad
                          \frac{D(x)}{K_c(x,z)} .
\]
All later steps have length b with proposal \(K_b(y,z)^2d\mu(z)\) and weight \(1/K_b(y,z)\). At the final step, including when \(p=1\), multiply the current weights by L of the new point. Let G be the product of empirical mean weights. Select one final z by these last weights and return the single row
\[
                       F_x=G\, K_f(z,\cdot)/L(z).
\]
It has norm G. Conditional expectation, or PO §1 tested against a vector in \(L^2(\mu)\), gives \(E F_x=K_a(x,\cdot)\). The last factor L cancels exactly in this expectation. The first proposal is a midpoint draw at width \(2c\), again with both outer pins equal.

The essential second moment is
\[
      E\|F_x\|^2\le
      D(x) M_{2f}\left(1+\frac{M_{2b}-1}{S}\right)^p .             \tag{3}
\]
To prove it expand \(EG^2\) by the two-copy identity of PO §2. Without a hit the term is \((K_{a-f} L)(x)^2\le D(x)M_{2f}\) by Cauchy after the initial c step. If that first step is a hit, the two weights times its proposal leave exactly \(D(x)\mu(dz)\) before any terminal L. If the first hit occurs later, the two initial free continuations until just before the hit give \((K_{c+jb}1)(x)^2\le D(x)M_{2b}\) for some \(j\ge0\). A hit after the first step resets the two paths to a common point with measure \(\mu\). Each intervening free run then pays at most \(\|K_{kb}1\|^2\le M_{2b}\), including \(k=0\) with \(K_0=I\). The last free run pays \(\|K_{kb} L\|^2\le M_{2f}\), including a last-step hit. Thus a pattern of l hits costs at most \(D(x)M_{2f}M_{2b}^l\). Averaging over independent inclusion probabilities \(1/S\) proves (3). The particular first length c gives the factor D for *every* x, with no inverse-diagonal integrability assumption.

## 2. An operator on the continuous space

Draw \(x\sim D\,d\mu/M_{2c}\). Run two conditionally independent row procedures there, denoted by \(F_x,F'_x\). One batch returns
\[
                   C=\frac{M_{2c}}{D(x)}\,F_x\otimes F'_x ,
\]
where \(v\otimes w\) takes y to \(v\langle w,y\rangle\) on the real Hilbert space. Using the same selected row twice would introduce a covariance term. Independence gives, for \(S\ge pM_{2b}\),
\[
    E C=K_{2a},\qquad
    E\|C\|_2^2\le e^2 M_{2c}^2 M_{2f}^2\le e^2 M_{2c}^4 .           \tag{4}
\]
Indeed the expectation is the integral of \(K_a(x,\cdot)\otimes K_a(x,\cdot)\) against \(\mu(dx)\), and the two factors D in the product of (3) cancel the squared denominator. Hilbert space variance for n independent batches gives
\[
             E\left\|n^{-1}\sum_i C_i-K_{2a}\right\|_2^2
                         \le e^2 M_{2c}^4/n .                      \tag{5}
\]
We use PO's computable pilots \(A_0=Z_{2b}(Z_{2c}/Z_{4c})^{b/c}\), \(B_0=Z_{2c}^2/Z_{4c}\). Choose \(S=\lceil p A_0\rceil,\ n=\lceil C_0 B_0^4/\delta^2\rceil\). The failure probability from (5) can be made smaller than \(1/32\) for an error allowance \(\delta/8\) by an absolute choice of \(C_0\).

Map back to \(L^2(dx)\) by multiplying rows by d. A selected unit row becomes
\[
              v_z=\frac{T^f(z,\cdot)}{\sqrt{T^{2f}(z,z)}} .
\]
This description avoids storing an array on the spatial slice. In all sampling and weight formulas replace U by T and \(M_{2c}\) by \(Z_{2c}\). The selections have the same law. Indeed the first weight scales by \(\lambda^c\), the later reciprocals by \(\lambda^b\), and L by \(\lambda^{f-b}\). The product G therefore scales by \(\lambda^{a-b}\). The coefficient \(M_{2c}/D\) scales by \(\lambda^{2b}\). The mean of these raw rank-one operators, called A, is thus the raw estimator for \(T^{2a}\), and (5) is the bound on \(A/\lambda^{2a}-U^{2a}\). In particular the normalization used only for the proof never has to be measured.

## 3. Readout and stability

Set \(B=T_*^{r/2}A/\lambda^{m/2}\), taking a zeroth power to mean identity. The event we need is
\[
                         \|B-U^{m/2}\|_2\le\delta .               \tag{6}
\]
In the ideal case (5) suffices since \(U^{r/2}\) is a contraction. The same event for the finite construction is verified in §4. The top singular value of B lies between \(1-\delta\) and \(1+\delta\), and its Hilbert–Schmidt distance to rank at most one differs from \(\sqrt{S_m}\) by at most \(\delta\). The distance assertion follows either from the singular value expansion or by minimizing over one-dimensional output projections and applying the triangle inequality. Dividing this distance by the top singular value gives R, proving (1). No simplicity condition or lower bound on the separation of the second and third levels enters the estimate.

The same event gives
\[
 \|Y/\lambda^m-U^m\|_1
     \le \delta(2\sqrt{M_m}+\delta),\qquad
 \left\|\frac Y{\operatorname{Tr}Y}-\frac{T^m}{Z_m}\right\|_1
     \le 4\delta+2\delta^2.                                      \tag{7}
\]
For the first inequality expand \(B^*B-(U^{m/2})^*U^{m/2}\) and apply Schatten Cauchy. For the second, normalization costs at most twice this error divided by \(M_m\ge1\). In particular the complete sorted eigenprobability list has summed absolute error at most the same bound, by the trace-norm eigenvalue inequality. All bounded thermal tests are controlled simultaneously on this event. Evaluating a given operator insertion still needs its own contraction.

For example if P runs over orthogonal projections commuting with T, then simultaneously
\[
 \left|\,\|P B P\|_2-\sqrt{\operatorname{Tr}(P U^m)}\,\right|\le\delta .
\]
The ratio \(\|P B P\|_2/\|B\|\) has the same scale-free bracket as (1) for this sector. For a symmetry group also preserving \(T_*\), finite sums of the section Gram entries with a group action at one pin implement character projections. This applies to the usual finite spatial translations. For the total excited count use the full transfer, since a single sector may miss other low levels.

## 4. Finite implementation of the operator estimate

Use SEED71qvzx §§1–2 on the original Haar space. Here is the needed precision and its role. For a face half or full coupling \(s=t/2,t\), take
\[
            e^{-2s}\sum_{j=0}^{l}\frac{[s(1+z)]^j}{j!},
 \qquad l=\left\lceil C(tV+\log(2m/\delta))\right\rceil ,
\]
with z the real part of the face. A binary length bound can replace the logarithm. Denote the transfer by \(T_*\). The common exponential factors can be dropped when sampling and evaluating R. They are retained for error analysis. Put \(\rho=9V\exp(-l+2(e-1)t)\), using the exponential Poisson tail bound. We have
\[
 (1-\rho)T(x,y)\le T_*(x,y)\le T(x,y),\quad
 \lambda_*=\|T_*\|\le\lambda,\quad
                 \|T-T_*\|_1\le3\rho\,\operatorname{Tr}T\le3\rho .    \tag{8}
\]
For the operator statements write \(T=g D_{\rm el}g\) with g the magnetic multiplier and \(D_{\rm el}\) the projected electric kernel. The truncated electric kernel is smaller in positive semidefinite order by the expansion in tensor powers of \((1,x_e)\), followed by the commuting site projection. The transfer using just that change is positive, dominated by T and loses at most \(\rho\operatorname{Tr}T\) by diagonal comparison. The two remaining multiplier changes each have relative operator cost at most \(\rho\) since they act by scalar functions between \(1-\rho\) and one. This proves (8). The last inequality uses the pointwise bound by one and probability Haar.

The product rational cubature in SEED71qvzx §1 can be taken exact to degree \(12l\) on each copy of the unit quaternions. It has positive rational weights and rational nodes of polynomial number and bit length in l. A site gauge meets six electric factors. A spatial endpoint link meets four magnetic and one electric factor. An integrated link between two sections therefore has degree at most \(10l\). Thus short cylinder compositions, normalizers of midpoint draws at grid pins, traces and section Gram entries agree with the cubature calculations. Run all particle identities and second-moment inequalities on the **weighted grid**. No equality of nonlinear expectations between the grid and Haar is used. In particular the term containing L before Cauchy may involve a square root outside the polynomial class. The polynomial subspace of degree at most \(5l\) separately on each spatial link embeds isometrically by evaluation. The polynomial transfer has range there and kills its orthogonal complement. The grid transfer has the corresponding range and zero complement. Equivalently each discrete rank-one section term maps to its actual polynomial extension by the inverse isometry on the evaluated subspace. The second-moment calculation therefore controls an operator on Haar space even though a grid draw itself is singular there.

Use (4)–(5) on this transfer, with its pilots. By pointwise comparison the pilot costs increase by at most an absolute factor since all lengths are at most m and \(m\rho\ll1\). The term \(M_{2c}^4\) in (5) uses the grid value in applying the inequality. We can bound the scaled error by \(\delta/8\) with probability at least \(31/32\), since \(\lambda_*\le\lambda\). Thus with \(P_*=T_*/\lambda\) the resulting exact finite-rule operator satisfies
\[
                     \|A/\lambda^{2a}-P_*^{2a}\|_2\le\delta/8 .
\]
To compare the product including the middle r steps, telescope integer powers of the contractions using (8). We have \(\lambda\ge e^{-12tV}\) by pointwise lower bounds. Let \(\tau=3\rho e^{12tV}\). Then
\[
 \begin{split}
 \|P_*^{2a}-U^{2a}\|_2&\le 2a\tau,\\
 \|P_*^{r/2}-U^{r/2}\|&\le\sqrt{r\tau},\qquad
 \|U^{2a}\|_2\le\sqrt{\operatorname{Tr}U}\le e^{6tV}.
 \end{split}
\]
The square-root inequality follows from operator monotonicity of the positive square root applied in both directions to a scalar perturbation of the identity. For example square-root monotonicity follows by integrating \(x/(x+s)\) with weight \(s^{-1/2}/\pi\). Hence the added Hilbert–Schmidt error is at most \(2a\tau+\sqrt{r\tau}e^{6tV}\le\delta/8\) with the displayed degree for large absolute C. This also handles odd m. No fractional power of a cylinder needs to be evaluated.

## 5. Work and rational evaluation of R

Write \(A=\sum_i h_i g_{z_i}\otimes g_{w_i}\), \(g_z=T_*^f(z,\cdot)\), with the positive row normalizations and the factor \(1/n\) absorbed into \(h_i\). Denote by H' the diagonal matrix of these coefficients. The two Gram matrices required are
\[
            L_{ij}=T_*^{2f+r}(z_i,z_j),\qquad
            J_{ij}=T_*^{2f}(w_i,w_j).
\]
In particular
\[
              \operatorname{Tr}Y^k=\operatorname{Tr}(H' L H' J)^k
                                  \quad(k\ge1).                    \tag{9}
\]
This uses only composition and cyclicity. The matrix inside the right side need not be symmetric. Its traces come from the positive operator Y. The powers of the common exponential constants canceled in computing R have no effect on (9) when both sides are scaled consistently.

Here are explicit precision details for the finite bound.

* Drop the common exponential per time step of \(T_*\), so the entries used for the contractions are rational. Every batch coefficient and both Gram matrices now have common scales determined by the lengths. The canceled transfer scale acts on A by its \(2a\)-th power and on Y by its m-th power. For error comparisons put it back. Each contraction sweeps a spatial direction with \(O(cm^2)\) live variables, since \(2f+r\le4c+3\). Its alphabet size is polynomial in l. Primitive factors have bounded arity. The product of denominators over their polynomially many different values, raised to polynomial powers, provides a common denominator of polynomial bit length for every pinned entry of a given length, as in PO §4.3. Here polynomial bit lengths allow \(m,t,\operatorname{bits}(t),\log(1/\delta)\).
* For categorical draws and positive coefficients use PO §4.3 with a common dyadic denominator. More explicitly, let N bound the number of choices in all batches, polynomial in \(n,S,m,1+t,l\). The bit length of N is polynomial since the pilots come from short rational contractions. Take log errors in individual weights and normalization factors at most
\[
                   \kappa=\frac{\delta\,2^{-\lceil 40tV\rceil}}
                                   {C(1+N)(1+m)} .
\]
The ceilings in the pilots are computable by comparing rational c-th powers. Square roots and positive factors can be rounded with polynomial bit lengths by the short contraction bounds. Use cumulative integer tables and couple parent and terminal draws with the exact prescription. While histories agree, each draw differs with probability at most \(C'\kappa\) by relative weight comparison. Capping integer rejections at \(\lceil\log_2(128N)\rceil+1\) trials costs failure probability at most \(1/128\). On matching choices round each final coefficient to a common dyadic precision with one further such log error. Its total log error is \(O(m\kappa)\). The sections are nonnegative functions, so the kernel of the difference in A is bounded pointwise in absolute value by \(O(m\kappa)\) times the exact sampled kernel. On the event in §4 the latter has Hilbert–Schmidt norm in scaled units at most \(e^{6tV}+\delta/4\). Consequently this adds at most \(\delta/8\) in (6), including the middle contraction. These choices leave ample probability and error slack in (1).
* Use a common denominator for the rounded \(h_i\), and the Gram denominators above. In each matrix product charge only the products of the common denominators of the two matrices. Numerator sizes after k factors have at most linear growth in k times the individual bit bounds plus \(O(k\log n)\). If the unscaled top eigenvalue is L', compute
\[
             (\operatorname{Tr}Y^k/n)^{1/k}\le L'
                           \le(\operatorname{Tr}Y^k)^{1/k}.
\]
Take \(k\ge C\log(2n)/\delta^2\). Evaluate the positive k-th roots outward by rational bisection with relative precision \(\delta^2/C\). This gives a multiplicative \(1+O(\delta^2)\) bracket for \(1+R^2\) by (9). Intersect with \(1+R^2\ge1\) and take outward square roots after subtracting one, allowing additive \(\delta/C\) rounding. The extra uncertainty in R is \(O(\delta)(1+R)\) since \(|\sqrt{x}-\sqrt y|\le\sqrt{|x-y|}\) for \(x,y\ge0\). Use the entire bracket in (1). A larger polynomial k gives any specified finer inverse-polynomial precision. The bit lengths suffice because the traces in (9) are nonzero rational numbers of the indicated sizes.

Thus the work apart from the displayed sweep and polynomial factors is \(O(nS+n^2+n^3)\), proving (2) by the pilot bounds. In (1) A can be taken as the rounded operator. The construction succeeds at the stated probability for that actual operator. Independent runs and medians of the lower and upper endpoints improve confidence. An accuracy increase may be necessary to decide a nearly saturated inequality.

## 6. Refinements and rates

First, one can spend the entire Hilbert–Schmidt error only once. Write \(s=\sqrt{S_m},\ u=\|B\|\). By the Hilbert–Schmidt singular-value inequality and the reverse triangle inequality on the tail,
\[
                 (1-u)^2+(s-uR)^2\le\delta^2.
\]
The singular-value inequality follows from the finite matrix trace inequality applied to the inner product in the squared distance, then Hilbert–Schmidt approximation by finite ranks. Minimizing the displayed left side over u gives the sharper bracket
\[
                       |s-R|\le\delta\sqrt{1+R^2}.                 \tag{10}
\]
When using a bracket for R, evaluate the lower expression at its lower endpoint, clipped at zero, and the upper expression at its upper endpoint. Both are increasing. The normalized trace-norm error in (7) also admits the bound \(2\delta/\sqrt{M_m}\). Regard the two operators in (6) as Hilbert–Schmidt vectors. The distance of \(U^{m/2}\) to the line through B is at most \(\delta\), so the sine of their angle is at most \(\delta/\sqrt{M_m}\). The difference of their normalized rank-one projectors has trace norm twice this sine, by restriction to their span. Partial trace is contractive on self-adjoint trace class and yields the two normalized right Gram operators, up to transpose.

Second, the cost powers in (2) can be reduced by averaging at each root. Independently on either side, replace \(F_x\) by the mean of \(q=\lceil B_0\rceil\) independent row procedures at the same x. Since \(\|K_a(x,\cdot)\|^2\le D(x)\), the new conditional second moment is at most
\[
               D(x)(1+e M_{2f}/q)\le(1+e)D(x).
\]
Consequently the new operator second moment is at most \((1+e)^2 M_{2c}^2\). Take \(n=\lceil C_0 B_0^2/\delta^2\rceil\). Retain \(nq\) section pairs. Each of the n columns on each side is now a positive linear combination of q sections. In (9) take the two \(n\times n\) Gram matrices of these combinations, including the middle transfer on the left, with scalar batch factors allocated to columns. There are \(O(n^2q^2)\) short evaluations. The argument for rounding applies by rounding the positive section coefficients and the positive batch scalars before forming the sums. In place of \(nS+n^2+n^3\) the work factor is \(nqS+n^2q^2+n^3\). Thus (2) holds also with
\[
                     M_{2b}M_{2c}^{6+b/c}+M_{2c}^{12}               \tag{11}
\]
inside the square brackets, with \(O(M_{2c}^6/\delta^2)\) retained pairs. The choice trades the single-section form of each batch for smaller sample and contraction bounds.

For the stated coefficient in (2), apply PO §5, which gives
\[
       \log M_{2b}=(\pi^2/120+o(1))V/b^3,\qquad
                      \log M_{2c}=o(V/b^3).
\]
The second relation absorbs every fixed exponent on \(M_{2c}\). The spatial sweep term remains subleading for fixed polynomial c. Another schedule is \(b=c=\lfloor\sqrt m\rfloor\). For large m this meets the length conditions. Assuming OH (1) at every fixed exponent, the log work for this *one schedule* is \(O_j(Vt^{-j})\) for every fixed \(j>0\). Indeed fix \(\alpha>\max(.60,j/3)\). Then \(2b\) lies above its threshold eventually and OH gives \(\log M_{2b}\le O_\alpha(Vt^{-3\alpha}\log t)\), while \(m^{5/2}\log m=o(Vt^{-j})\). This is still conditional on the fixed-order paper inputs. Neither this observation nor (10) bounds the actual residual.

### A cost check on PO

The leading constant in PO (3) cannot be reduced just by estimating the same relative variance of the same particle average more carefully. For PO's original scalar construction, denote its lengths again by \(p,f\) as in **PO §1**, with \(h=m\). The all-hit pattern in PO (5) alone gives relative second moment at least
\[
            \frac{M_{2c} M_{2f} M_{2b}^{p-1}}{S^p M_m^2}.
\]
Indeed \(K_{2c}(x,x)\le1\) and the integral for that pattern is at least \(M_{2f}\). When \(2f\le m\) the first two factors in the numerator dominate \(M_m^2\). If an average of n independent batches has bounded relative second moment, the single-batch relative second moment is \(O(n)\), so
\[
                    n S\ge C^{-1/p} M_{2b}^{1-1/p}.
\]
This holds on the exact continuous model. It also holds up to absolute constants on PO's lifted grid with the bounded final correction, by (9) of PO and the pointwise kernel bounds there, which give \(|\log(\lambda_{\rm grid}/\lambda)|=O(1/m)\) from nonnegative Rayleigh tests. Thus for \(p\to\infty\) in PO (3) the leading order in the logarithm of the population work is attained for that second-moment criterion. It places no lower bound on arbitrary estimators, on the high-probability performance of a quotient, or on the general computational difficulty of the Wilson gap.

## 7. Testing the thermal contrast itself

The same matrix gives \(\widehat H=\operatorname{Tr}(Y^2)/(\operatorname{Tr}Y)^2\) by (9). In fact the spectral estimate controls the small quantity at the pure endpoint. Let x and y be the singular value lists of \(U^{m/2}\) and B and let \(\bar x,\bar y\) be their \(\ell^2\) normalizations. Their angle has sine at most \(\delta/\sqrt{M_m}\) by (6) and the singular-value inequality. The vector \((\bar x_i\bar x_j)_{i<j}\) has norm \(\sqrt{(1-H)/2}\), with the analogous identity for y. The difference of these vectors has norm at most
\(\|\bar x\otimes\bar x-\bar y\otimes\bar y\|_2/\sqrt2\), which is the sine of their angle. Thus
\[
             |\sqrt{1-H}-\sqrt{1-\widehat H}|
                        \le \sqrt 2\,\delta/\sqrt{M_m}\le\sqrt2\,\delta .
\]
This gives a direct test against \(1/\sqrt{18}\). In particular this test does not force the stronger condition \(S_m\le.030\).

## 8. Reusing the sections on a time interval

The following argument also gives an approximate sampler with reusable preprocessing. Run the construction for a return of length \(h=m-\ell\ge8c\) on the **same spatial cube**. In (6) replace m by h and write \(F=U^{h/2}\), \(D'=B-F\), \(C=B^*B=Y/\lambda^h\). Since the section coefficients, the polynomial kernels and the middle integer power are nonnegative, C is entrywise nonnegative. The observed interval of length \(\ell\) includes its two endpoint slices and all interior variables. For an interval event E, let \(J_E\) be its Wilson kernel divided by \(\lambda^\ell\). Thus \(0\le J_E\le U^\ell\) entrywise. For \(\ell=0\) read this as multiplication by an indicator. Then \(\|J_E\|\le1\) by absolute values, and
\[
           \|F J_E\|_2,\ \|J_E F\|_2
                 \le\sqrt{M_{m+\ell}}\le\sqrt{M_m}.
\]
In this comparison F has nonnegative entries if h is even. For **odd h**, use instead
\(\|F J_E\|_2^2=\operatorname{Tr}(J_E^* U^h J_E)\) and its reversed version, comparing all factors by their nonnegative kernels. This argument works for both parities. Consequently, uniformly over E,
\[
 |\operatorname{Tr}[(C-U^h)J_E]|\le2\delta\sqrt{M_m}+\delta^2 .
\]
For the quadratic term use \(\|D'\|_2^2\|J_E\|\). For the other two use the displayed bounds and Schatten Cauchy. The signed difference has this bound also against any multiplier of absolute value at most one on observed variables, by inserting absolute values in the trace comparison. Dividing by the total masses, the two probability laws on that interval have total variation distance at most \((2\delta\sqrt{M_m}+\delta^2)/M_m\). The denominator here is the long trace, avoiding an \(M_h/M_m\) loss when the observed interval is large.

For the finite construction one may work entirely in the continuous polynomial law for this sampling step. Use (5) and the rounding proof for that law, replacing the normalizer by \(\lambda_*\) throughout. The same scaled error holds, since \(\lambda_*\ge(1-\rho)\lambda\) and the degree has ample slack. The full continuous polynomial ring differs in total variation from the Wilson ring by \(O(m\rho)\) from the pointwise factor comparison.

Build the estimates for all \(8c\le h\le m\). Increase the batch count by a factor \(O(m)\) and reduce the rounding and coupling failure allowances accordingly so the good events hold simultaneously with probability at least \(7/8\). For each successful table the following is a single fixed sampling law.

* Draw the initial slice with density proportional to \(Y_m(x,x)\).
* Given the starting slice x and latest slice y, propose the next slice z with conditional density proportional to \(T_*(y,z)Y_{m-i-1}(z,x)\), where i is the number of steps already taken. Use this rule as long as \(m-i-1\ge8c\). Include the temporal links of this step under the corresponding conditional polynomial law.
* Complete the last \(8c\) steps by the exact polynomial bridge. If \(m=8c\) only the initial and final rules are needed.

At each advance the proposed conditional is the one from the approximate joint interval law using that return, even though the previously generated prefix may have come from a different approximation. Under the **true polynomial** prefix its expected conditional total variation error is at most twice the joint interval error, by adding and subtracting the product of the true prefix marginal and the proposed conditional. Replacing transitions from last to first thus costs \(O(m\delta)\) in total variation, with no worst-pin condition. The total error to Wilson is \(O(m(\delta+\rho))\). Use \(\delta\) of order the desired accuracy divided by m.

To see the cost per additional draw, expand each \(Y_h\) in its at most \(n^2\) nonnegative pairs of sections. For example a step uses the section at x on one end and integrates \(T_*(y,z)T_*^f(z,w)\) on the other. Thus sampling the pair and then the step uses only pins of length \(1+f\) and previously tabulated Gram factors. The initial slice uses an overlap at length \(2f\). For the variant (11) allow \((nq)^2\) pairs. Additional draws require no new population of size S.

These last draws can be made on continuous Haar coordinates in the ideal arithmetic model. With some pins already set, integrate unassigned links by exact polynomial cubature. The conditional unnormalized density in a single link is a nonnegative polynomial of degree at most \(12l\). In the space of such degree-bounded polynomials on the sphere, the reproducing kernel has constant diagonal equal to its dimension d' by rotation invariance and integration. Cauchy gives absolute kernel bound d'. Reproduction therefore bounds the conditional density by d' times its Haar integral. Ordinary one-link Haar rejection needs at most d' trials in expectation, with d' polynomial in l. This includes each short bridge and handles the continuous pins. It avoids identifying the discrete integration nodes with continuous samples.

Under OL at the schedule in (2)–(3) of PO, the logarithm of the conditional expected work per additional field is \(o(V/b^3)\) at fixed total variation tolerance on the good preprocessing event. The one-time work still has the leading upper bound in (2) of this note. Draws with fresh randomness are independent **conditional on the table**. To approximate a large joint law pay the accumulated total variation error or rebuild independently.
