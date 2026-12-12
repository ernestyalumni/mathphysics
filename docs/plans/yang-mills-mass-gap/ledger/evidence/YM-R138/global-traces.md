# YM-R138 | A symmetric array attaining the local entropy bound in the limit

**Label.** Conjectured under the program's standard for a paper proof. See `notes/YM-R138r-review-record.md` for the independent reports. This appendix concerns the abstract hypotheses of `notes/YM-R138-sharp-entropy.md`, equation (12). Its conclusion is unnecessary for the finite upper bounds in that note.

## 1. Target and the axis condition

Fix an integer \(m\ge2\) and \(0<w\le1/4\). We construct symmetric arrays on **all** quadruples of positive integers. On holding any three coordinates fixed, the function of the fourth has the form
\[
                       Z(x)=\sum_{\nu=1}^{N} \lambda_\nu^x,
 \qquad 0<\lambda_\nu<\infty.                                            \tag{A1}
\]
The finite dimension \(N\) can depend on those three coordinates. Equivalently all coefficients of like positive bases are nonnegative **integers**, and some coefficient is positive. Products preserve (A1) by tensoring the lists. Coordinate permutations and separate convexity of \(\log Z\) hold.

Use \(p,q,\rho\) as in the note. We will have \(K_m=\phi(w)\) exactly and
\[
 H(p)\longrightarrow H_1(w),\qquad H(q)\longrightarrow H_2(w),
 \qquad H(\rho)\longrightarrow0.                                         \tag{A2}
\]
For each fixed array the powers in (A1) determine the positive spectrum uniquely, by successively recovering the largest base and its multiplicity. Thus these are the actual coordinate entropies.

The starting array \(1+\tau^V\), with \(V\) the product of the four sides, is binary on every axis. We want to keep this binary law in the short direction and replace it by a single level when a **different** coordinate equals \(m\). The construction first makes that replacement algebraically. Two corrections ensure integer multiplicities even at short or repeated sides. Their effects on the selected boxes can be made arbitrarily small.

## 2. A correction for finitely many initial lengths

We first record an arithmetic device for a pair \(X,Y\) of positive integers. Suppose a symmetric construction will sum a function of \(X=x_i\) and \(Y=\prod_{j\ne i}x_j\) over \(i\). For fixed \(Y\), integer trace coefficients as a function of \(X\) are sufficient for axis \(i\). For fixed \(X\), integer trace coefficients as a function of \(Y\) are sufficient for each of the other axes, since \(Y\) is then a positive integer multiple of the variable length.

Suppose a term already has nonnegative integer coefficients along \(X\) for each \(Y\). In the \(Y\) expansion for fixed \(X\) allow finitely many rational coefficient defects at each \(1\le X<m\). We leave the expansions at \(X\ge m\) unchanged except for additions with nonnegative integer coefficients. Process the exceptional values \(r=m-1,m-2,\ldots,1\) in that order. For a base \(b>0\) needing a positive addition \(k/N\) at \(X=r\), choose positive integers \(k,N\), a large integer \(n\), and put
\[
 U=N^{r+1},\quad V_0=U n^{2r+1},\quad \lambda=n^{-2},\qquad
 B=\left(\frac b{U+V_0\lambda^r}\right)^{1/r}.
\]
Add
\[
       R(X,Y)=\frac{k}{N^{r+1}}N^X B^{XY}(U+V_0\lambda^X)^Y.              \tag{A3}
\]
As a function of \(Y\) there is one base \(B^X(U+V_0\lambda^X)\) with coefficient \(kN^{X-r-1}\). At \(r\) these are exactly \(b,k/N\). Above \(r\) the coefficient is integral. Below \(r\) it is rational and can be handled later. As a function of \(X\) at fixed \(Y\), expand the last power by the binomial formula. The bases are \(NB^Y\lambda^j\), with coefficients
\[
  \frac{k}{N^{r+1}}\binom Yj U^{Y-j} V_0^j,\qquad 0\le j\le Y.
\]
All are nonnegative integers because \(Y\ge1\) and both \(U,V_0\) are multiples of \(N^{r+1}\). One may raise each offending coefficient at \(r\) to the next nonnegative integer. This introduces at most one new defect per earlier length. The descending procedure is finite.

For any fixed finite collection of test points with \(X\ge m\), the additions can have arbitrarily small mass and entropy effect in **any** coordinate direction. Indeed \(U+V_0\lambda^r=U(1+n)\) while \(U+V_0\lambda^X\le U(1+1/n)\) for \(X\ge m\). At such a fixed pair \(R(X,Y)=O(n^{-XY/r})\). Each contributing base has absolute logarithm \(O(1+\log n)\) on each of the finitely many axes and points under consideration. For fixed \(x>0\), an added list of total mass \(\sum\lambda^x=o(1)\) and \(\sum\lambda^x|\log(\lambda^x)|=o(1)\) is negligible in the normalized entropy whenever the original mass stays bounded away from zero and the entropy stays bounded. This follows by expanding \(H=\log Z-\sum\lambda^x\log(\lambda^x)/Z\). Choose each new \(n\) in succession, with any prescribed summable budget for these errors. The bases produced at earlier lengths may be large, but they are fixed when that length is reached.

## 3. The primary array

Write \(P_i=V/x_i\) and \(T=(2m)^3\). Let \(l\) tend through large integers. All growth estimates below hold at fixed \(m,w\). Take
\[
 \delta=\frac{l}{l-1},\qquad G=l^m(l-1),\qquad
 D(X)=\frac{l^X}{G}-\delta=\frac{l^{X-m}-1}{l-1}-1 .
\]
Here \(D(m)=-1\), \(D(X)\) is a nonnegative integer for \(X>m\), and \(D(X)\) is rational for smaller positive \(X\). Set
\[
 \begin{split}
 a&=G l^{10m},\qquad w_l=w-l^{-1/2},\\
 b&=G\left\lfloor (a/G)w_l^{1/T}\right\rfloor,\qquad
 c=\left\lceil \big(\delta(a^T+b^T)\big)^{1/T}\right\rceil,\qquad
 J=2\delta a^{T-1},\\
 Q&=a^{-1/m},\qquad \tau=(b/a)^{1/m}.
 \end{split}
\]
Use \(l\) large enough that \(0<b<a\). The integer \(J\) is chosen to cover all \(Y<T\). Define
\[
 F(X,Y)=Q^{XY}\big[c^Y+(a^Y+b^Y)D(X)+J\big],
 \qquad Z_0(x)=1+\tau^V+\sum_{i=1}^4 F(x_i,P_i).                         \tag{A4}
\]
As a function of \(X\), \(F\) has just two terms,
\[
 \big[c^Y-\delta(a^Y+b^Y)+J\big](Q^Y)^X
 +\frac{a^Y+b^Y}{G}(lQ^Y)^X .
\]
Both coefficients are integral. The first is nonnegative for \(Y<T\) by the choice of \(J\), and for \(Y\ge T\) by
\(c^Y\ge\delta^{Y/T}(a^T+b^T)^{Y/T}\ge\delta(a^Y+b^Y)\).
The second is positive.

As a function of \(Y\), \(F\) has bases \(Q^X c,\ Q^X a,\ Q^X b,\ Q^X\), with coefficients \(1,D(X),D(X),J\). Apply the procedure (A3) to \(F\) for \(X<m\). Use the resulting same corrected function \(\widehat F\) at every position in (A4), thereby preserving symmetry. At \(X=m\), the original two negative terms have bases \(1\) and \(b/a=\tau^m\). They contribute precisely \(-1-\tau^V\) as functions of any coordinate distinct from \(i\). Every additional term from (A3) has nonnegative integral multiplicity at that length.

## 4. Repeated sides

For any variable coordinate, let \(j\) of the other three sides equal \(m\). The two initial bases from \(1+\tau^V\) have remaining multiplicity \(1-j\) each, before counting any additional positive contributions to them. To cover the cases \(j=2,3\), take a further large integer \(n\), put
\[
 U(X)=1+n^{2m+1}n^{-2X},\qquad B=U(m)^{-2/m},
\]
and add the symmetric sum
\[
    (1+\tau^V)\sum_{i<k} B^V U(x_i)^{P_i} U(x_k)^{P_k}.                   \tag{A5}
\]
Every summand is a positive integer trace on each axis. For a variable in the pair, expand the power with fixed integral exponent \(P_i\) or \(P_k\). For a variable outside the pair all the exponents are linear in that variable. Each pair of fixed sides equal to \(m\) contributes exactly \(1+\tau^V\), since its remaining factor is \(B^V U(m)^{2V/m}=1\). Thus the net multiplicities are at least \(1-j+\binom j2\ge0\) for \(0\le j\le3\).

The corrected array \(Z\) has (A1) and full permutation symmetry, and is everywhere strictly positive, for example by the positive second coefficient in the \(X\) expansion of \(F\). At either \((m,2m,2m,2m)\) or \((2m,2m,2m,2m)\) every pair has at most one side equal to \(m\). Its term tends to zero as \(n\to\infty\), since \(U(m)=1+n\), \(U(2m)\le1+1/n\). The decay is by a positive power of \(n\), and the absolute logarithms of the bases in the finite expansions are \(O(1+\log n)\). For each \(l\) choose the corrections in (A3) and (A5) so that their combined contributions to mass and to the absolute logarithmic moment at the two target rectangles, on each axis, are less than \(l^{-2}\).

## 5. The surviving laws

Evaluate first along \(X=x_1\) with the other sides \(2m\), at lengths \(X=m,2m\). Then the two baseline powers at length \(m\) have masses \(1\) and \(v=(b/a)^T=w-l^{-1/2}+O(l^{-10m})\). At \(2m\) their masses are \(1,v^2\). We check that all extra mass at either length is \(O(1/l)\).

- The term \(F(X,T)\) in its two-base expansion has mass from the first base at \(X=m\) of order \(O(1/a)\), since \(c^T=\delta(a^T+b^T)+O(a^{T-1})\). The second contributes \((1+v)/(l-1)\). Both bases are below one for large \(l\), so these estimates suffice for \(X=2m\) too.
- Each term with another fixed side \(2m\) has at \(X=m\) the value \(F(2m,T/2)\). Its \(c,a,b\) terms together are \(O((1+l^m)a^{-T/2})\), since \(c/a\) stays bounded and \(D(2m)=O(l^m)\). Its \(J\) term is \(O(1/a)\). These powers also decrease on moving to \(X=2m\), as \(Q^{2m}=a^{-2}\).
- All the bases here have logarithms \(O(\log l)\) in absolute value, with constants allowed to depend on the fixed \(m,w\). Hence the extra absolute logarithmic moment tends to zero.

For the transverse entropy at \((m,2m,2m,2m)\), vary any \(2m\) coordinate while fixing one side at \(m\). In (A4) the term with that fixed side cancels both baseline powers exactly. Its remaining \(c\) term has multiplicity one and mass
\[
                        (c/a)^T=\delta(1+v)+O(1/a).
\]
Its \(J\) term is \(O(1/a)\). All other primary contributions are nonnegative. The total partition here is \(1+v+O(1/l)\) by the first calculation, so their combined remaining mass is \(O(1/l)\). Their absolute logarithmic moment again tends to zero. The errors already allowed in (A3) and (A5) have the same negligible effect. The full grid is the domain of the arrays. Saturation is approached only at the selected boxes. This proves (A2) with costs tending to \(\phi(w)\).

To fix the cost exactly, the same estimates give \(K_m(Z)=\phi(v)+O(1/l)\). Since \(\phi'(w)>0\), the positive difference \(\phi(w)-\phi(v)\) has order \(l^{-1/2}\), dominating the error. Hence \(K_m(Z)<\phi(w)\) eventually. Write \(\epsilon=\phi(w)-K_m(Z)>0\). Choose \(0<\sigma<1\) with \(\phi(\sigma^{mT})=\epsilon\), possible for large \(l\) since \(\epsilon\to0^+\). Multiply \(Z\) by \(1+\sigma^V\). The cost adds exactly \(\epsilon\). The three spectral laws are each tensored with a binary law whose entropy tends to zero, so (A2) persists.

## 6. Boundary

The construction works at any one prescribed \(m\) and uses finite but unbounded dimensions. It uses no promise of a common local action as the transverse box changes. If an upper normalization \(Z\le1\) on all rectangles is desired, for each individual array multiply by \(\exp(-c_0 V)\) with \(c_0\) sufficiently large. Every factor above has absolute value bounded by \(\exp(O(V))\) for that array, since \(x_i,P_i\le V\), \(x_iP_i=V\), and there are finitely many terms. This normalization scales all eigenvalues on a fixed axis equally and leaves the costs and entropies invariant.

In the example, changing a short side even by one can radically alter a neighboring spectrum. This appendix makes **no** assertion that one finite increment attains the derivative bound or that consecutive boxes saturate it. A bound using local Wilson structure or several coupled lengths might still improve the finite recurrence.
