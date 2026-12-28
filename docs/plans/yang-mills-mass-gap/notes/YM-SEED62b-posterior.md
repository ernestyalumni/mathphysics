# YM-SEED62b. Actual conditional prediction after selection on a Wilson component

## Result

Use SEED62, including \(R_0\le R\le L^{1/4}\), \(L\le d\le s\), \(2\le p\le C_0\sqrt T\), with sufficiently large coupling. Denote the ordinary field law by \(\mathbb P\), the component by H, its ordinary and exterior-conditional laws by \(\mu,\mu_d\), and set
\[
 Z=\delta^2\mathcal C_d\mathcal U_n,\qquad
 \nu(dx)=\frac{x^2-c}{2c^2}G(dx),\qquad G=N(0,c),\qquad c=c_R.
\]
Write \(\|\cdot\|_{\rm v}\) for the mass of the absolute measure. For any deterministic Borel \(0\le w(x)\le1\) with \(a=\mu w>0\), use the actual new law
\[
      d\mathbb P^w=\frac{w(H)}a\,d\mathbb P,\qquad
      \mu^w=\frac{w\mu}{a},\qquad
      \mu_d^w=\frac{w\mu_d}{a_d},\qquad a_d=\mu_d w .
\]
Thus the **conditional law itself changes**. Put
\[
       \nu^w=\frac{w\nu-(\nu w)\mu^w}{a},\qquad
       Z^w=Z-E^w Z .
\]
For \(a\ge\tau\), uniformly over such choices, I obtain
\[
 \boxed{\begin{split}
 \left\|\ \|\mu_d^w-\mu^w-Z^w\nu^w\|_{\rm v}\ \right\|_{L^p(\mathbb P^w)}
             &\le C\left(\frac{\sigma}{a}+\frac{\tau^2}{a^2}\right),\\
 \|Z^w\|_{L^p(\mathbb P^w)}&\le C\tau .
 \end{split}}                                                       \tag{1}
\]
Here \(\tau=R^5/(\beta T)\), \(\sigma=\tau/R\), and \(T=\min(s,\lfloor\beta^{1/4}\rfloor)\). The leading variable is the original exterior predictor recentered under the new law. The signed measure multiplying it changes.

For a hard selection \(w={\bf1}_{[-\eta,\eta]}\) with \(\eta=R^{-1/3}\), the actual conditional contrast satisfies
\[
 \boxed{\displaystyle
 \left\|\ \|\mu_d^w-\mu^w\|_{\rm v}\ \right\|_{L^p(\mathbb P^w)}
                           \le C\tau R^{-2/3}.}                    \tag{2}
\]
This is a bound on the remaining prediction of H among accepted samples. The information in acceptance itself is a separate quantity.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED61, SEED61b and SEED62. The PI proposed the signed ratio for positive bounded likelihoods. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED61-conditional-moments SEED61b-tilted-response SEED62-even-tests
do
    git show faefc2eab:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Remove the inverse conditional probability

Write
\[
 \Delta=\mu_d-\mu=Z\nu+\epsilon,\qquad
 B=\|\Delta\|_{\rm v},\qquad B_0=\|\epsilon\|_{\rm v}.
\]
SEED61b (1) and SEED62 (1) give
\[
          \|Z\|_p+\|B\|_p\le C\tau,\qquad \|B_0\|_p\le C\sigma      \tag{3}
\]
with the same bounds at any fixed multiple of p after increasing \(C_0\). On signed measures let
\[
      P_w\lambda=w\lambda-(\lambda w)\mu^w,\qquad
      \|P_w\lambda\|_{\rm v}\le2\|\lambda\|_{\rm v}.
\]
For \(\Delta^w=\mu_d^w-\mu^w\) the exact identity is
\[
   a_d\Delta^w=P_w\Delta,\qquad
   \Delta^w=\frac{P_w\Delta}{a}-\frac{a_d-a}{a}\Delta^w .           \tag{4}
\]
Bayes gives the first equality with the original raw exterior. The exterior has density \(a_d/a\) under \(\mathbb P^w\) relative to the original exterior. If \(a_d=0\), any probability can represent \(\mu_d^w\) there and (4) still holds, since \(w\mu_d=0\). In this finite Wilson setting the interior density is strictly positive and H reads only interior links, so positive ordinary mass also implies positive conditional mass almost surely.

Use \(\|\Delta^w\|_{\rm v}\le2\) once on the right of (4), then use the resulting bound there again. Since \(|a_d-a|\le B\), pointwise
\[
 \|\Delta^w\|_{\rm v}\le\min(2,4B/a),\qquad
 \|\Delta^w-Z\nu^w\|_{\rm v}\le 2B_0/a+4B^2/a^2 .                  \tag{5}
\]
This pays the entire small-denominator region without an inverse moment.

For any exterior random variable X,
\[
       \|X\|_{L^p(\mathbb P^w)}
          \le (1+C\tau/a)^{1/p}\|X\|_{2p}
\]
by the second norm of \(a_d/a\) and (3). Moreover
\[
                |E^w Z|=|E[(a_d-a)Z]|/a\le C\tau^2/a
\]
since \(EZ=0\). The signed measure has norm at most \(2\|\nu\|_{\rm v}/a\le C/a\). Apply these bounds to (5) to obtain (1). This argument allows w to depend on the regulator, with fixed w used for both normalizations.

### 2. A narrow central window

First the ordinary law has
\[
                    \|\mu-G\|_{\rm v}\le C b^2,
                    \qquad b=\delta R^4.                          \tag{6}
\]
Use the same identity as SEED62 (4) for \(E f(H)-Gf\) rather than the difference of the two Wilson expectations. For an even smooth bounded f the first Stein solution u is odd with \(Gu=0\). Hence exactly
\[
 E f(H)-Gf=E[\mathcal D u(H)+\Omega u'(H)
                     +A v_s(H)+J\Omega' v_s'(H)] .
\]
Both solutions and derivatives are bounded uniformly for \(|f|\le1\). SEED62 (3) gives (6), using the variation duality and symmetry of that note. No shifted exterior law is needed for (6).

For \(0<\eta\le1\) put \(I=[-\eta,\eta]\) and \(w={\bf1}_I\). Since \(c\) ranges in a compact subset of \((0,\infty)\), \(G(I)\asymp\eta\). For \(\eta\ge C_1 b^2\) with a sufficiently large fixed \(C_1\), (6) implies \(a\asymp\eta\) and \(a\ge\tau\), since \(b^2/\tau=R^3 T\). Now
\[
 P_w\nu=\frac{P_w(x^2 G)}{2c^2}-\frac{P_w(G-\mu)}{2c}.
\]
The constant term on I cancels against the **actual** \(\mu^w\), up to the difference \(G-\mu\), because \(P_w\mu=0\). The first numerator has norm at most \(2\eta^2G(I)\). Consequently
\[
 \|\nu^w\|_{\rm v}\le C(\eta^2+b^2/\eta),\qquad
 \left\|\ \|\Delta^w\|_{\rm v}\ \right\|_{L^p(\mathbb P^w)}
     \le C\left[\tau\eta^2+\frac{\tau b^2+\sigma}{\eta}
                                       +\frac{\tau^2}{\eta^2}\right]. \tag{7}
\]
For \(\eta=R^{-1/3}\), the gate holds uniformly at sufficiently large coupling by \(R^4\le L,\ \delta\le L^{-3}\). Also \(b^2R\) and \(\tau R^{4/3}\) are bounded. This proves (2) with acceptance probability comparable to \(R^{-1/3}\).

For comparison the conditional probability of acceptance **before** selection obeys
\[
       a_d-a=Z\nu(I)+\epsilon(I),\qquad
             \nu(I)=-G(I)/(2c)+O(\eta^2G(I)).
\]
Its first coefficient need not cancel. In particular (2) cannot be substituted for the variation of the original joint law without paying the rejected readings and the acceptance decision.

## Not done / not checked

**GAP:** The likelihood here is a function of the same single component. Reweighting by other probe coordinates, a change of the whole plaquette action, prediction of a joint grid and a supremum over all exterior pins are outside this argument. The interface volume, complement, corner, approximation errors and both trace tails remain. These estimates use the issued finite law with cutoff first and then the same outer returns. No first-mask or continuum gap claim follows.

## Resume here

For the original unselected law test how much of the signed variation estimate transfers to information or to normalized scalar prediction. A small variation error alone need not be small in a density-ratio norm on rare events.
