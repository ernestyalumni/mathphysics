# YM-SEED71qvj. A true squared-norm estimate for charged layer polynomials

## Result

Keep the actual inward prediction \(m_r=E[S\mid X_r]\) at the deterministic radius of SEED71qvc. Fix any list of active j steps \(t\in I\) in \([0,s)\), with no repetitions. For each t let \(L_t\) be all M longitudinal rail links on that step, \(M\asymp s^2\), and let A contain the remaining observations of \(X_r\), including all transverse links and B.

Given A, specify one subset of at most \(n_t\) links in \(L_t\) and a degree \(d_t\ge1\), with \(n_t,d_t\) deterministic positive integers. The subsets can depend measurably on A. Let \(\mathcal V_b\) be the closed linear span in the true \(L^2(X_r)\) of the following tests. Allow up to b exceptional steps per test, with unrestricted readings of their entire layers. In each other layer use only the specified subset with polynomial degree at most \(d_t\) in its real quaternion coordinates, counting total degree in that layer. Coefficients can depend arbitrarily on A and all exceptional layers. Different terms can use different exceptions. Take bounded coefficients first and then closure. Write P for orthogonal projection onto \(\mathcal V_b\).

For an absolute \(0<c<1\), set
\[
   k_t=\lceil d_t/2\rceil,\quad
   \delta_t=\left(\frac{c}{(1+\beta)^2 n_t}\right)^{k_t},\quad
   D=\sum_{t\in I}\delta_t.
\]
Then with independent comparison bits of probabilities \(\delta_t\),
\[
 \boxed{\qquad
      \|P m_r\|_2^2\le\Pr\left(\sum_t\mathrm{Bern}(\delta_t)\le b\right)
                     \le \exp[b-(1-e^{-1})D] .\qquad}               \tag{1}
\]

For instance if \(|I|\asymp s,\ \beta\asymp\log s,\ d_t=1,\ n_t\le C s^{1-\alpha}\) for fixed \(0<\alpha<1\), then \(D\ge c' s^\alpha/\log^2 s\). One can allow \(b\le D/4\) and still get exponential decay in D. Degree three permits \(n_t=o(\sqrt{s}/\log^2 s)\) for diverging D on this same family. There is no charge for coefficient count or supremum in this norm. Using all \(M\asymp s^2\) rails at every layer gives an insufficient deficit even in the linear case.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71h, SEED71qvc and the Haar integral bounds below. The PI checked the spherical density ratio and the two-color Hölder step. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71-actual-pins SEED71h-longitudinal SEED71qvc-radial-response SEED71qvi-fresh-runs
do
    git show bec80b1c2:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A small randomized rotation in one actual layer

Condition on the full raw complement H of all the \(L_t\) under consideration. Both A and S are fixed there. No plaquette touches two distinct steps of longitudinal edges, so the conditional distribution is a product over t. Write \(\mu\) for one conditional layer. It can include hidden external fields. The conditional law of a single edge with the others fixed is proportional to \(e^{r u_0}\) in a rotated quaternion coordinate, \(0\le r\le6\beta\). The conditional law of a checkerboard class at fixed other color is a product of such laws, since no face meets two edges of the same color.

Choose at most n links in this layer. Independently multiply each on the left by \(x+\sqrt{1-x^2}\,\mathbf n\), where the imaginary unit \(\mathbf n\) is uniform on the sphere. Use \(-1\le x\le1\) and denote the resulting law by \(\mu_x\). For an absolute small \(c_1>0\) we claim
\[
           E_\mu(d\mu_x/d\mu)^2\le C,\qquad
           0\le 1-x\le q=\frac{c_1}{(1+\beta)\sqrt n}.              \tag{2}
\]
This uses true Wilson weights including the interactions between colors.

Set \(\epsilon=1-x\). For a single link of field length r put \(t=u_0\) in pole coordinates. The new density divided by the old is
\[
          a=e^{-r\epsilon t}\frac{\sinh z}{z},
           \qquad z^2=r^2(1-x^2)(1-t^2).
\]
Indeed the inverse rotation in the old density gives the exponent \(r x t\) plus a term uniform on \([-z,z]\), by the imaginary sphere average. The formula at zero is by continuity. We have \(E a=1\) under the old law,
\[
          |\log a|\le C r\epsilon(1+r(1-t)),\qquad
          E e^{r(1-t)/2}=J(r/2)/J(r)\le 2^{3/2}.
\]
Use \(\log(\sinh z/z)\le C z^2\) and the Haar radial integral of SEED71 §2 with the change \(1-t=2v\) in the numerator. For \(p=3,4\), expand \(a^p-1-p(a-1)\), whose magnitude is bounded by \(C_p|\log a|^2 e^{p|\log a|}\). The exponential estimate gives \(E a^p\le1+C_p r^2\epsilon^2\) for \(r\epsilon\) small enough.

Let \(Q_1,Q_2\) act on measures by this randomization on the chosen links of each color in turn. The one-color ratios \(a_i=dQ_i\mu/d\mu\) have third and fourth moments at most \(\exp(C n\beta^2\epsilon^2)\) by conditioning, multiplication and averaging. For the combined update put \(b'=dQ_2Q_1\mu/dQ_2\mu\). Its fourth moment under \(Q_2\mu\) is at most \(E_\mu a_1^4\) by conditional Jensen after the common channel. Thus
\[
 E_\mu (b'a_2)^2
       =E_{Q_2\mu}[(b')^2 a_2]
       \le (E_\mu a_1^4\, E_\mu a_2^3)^{1/2}.
\]
This proves (2) and uses no conditional product after the first update.

### 2. A true variance deficit for odd polynomials

Let f be any real odd test polynomial in the chosen links of the layer, of degree at most d, with oddness under their simultaneous negation. Write \(k=\lceil d/2\rceil,\ b_0=\mu f,\ v=\operatorname{Var}_\mu f\). The polynomial \(P_f(x)=\mu_x f\) has degree at most d. In each monomial expansion the terms with odd counts of imaginary-axis factors on any link vanish under its sphere average. Even counts leave powers of \(1-x^2\) of the corresponding half degree. Changing x to \(-x\) and negating all the independent axes negates all the selected output links, so the polynomial is odd. Use the same polynomial on the entire interval. It has the form \(x Q(x^2)\), \(\deg Q\le k-1\).

By (2) and Cauchy, \(|P_f(x)-b_0|\le C\sqrt v\) when \(1-q\le x\le1\). On \(1-q\le y\le1\) it follows that
\[
                  |Q(y)-b_0 y^{-1/2}|\le C'\sqrt v .
\]

Take the kth forward difference with step \(q/k\) starting at \(1-q\). It kills Q, and the kth derivative of \(y^{-1/2}\) has constant sign and magnitude at least \((2k)!/(4^k k!)\) there. Integrating that derivative over the difference cube yields
\[
        C'\sqrt v\ge |b_0|2^{-k}(q/k)^k(2k)!/(4^k k!)
                            \ge |b_0|(c_2 q)^k .
\]
For the second inequality use \((2k)!/k!\ge k^k\). Absorb absolute factors, including the passage from \(b_0^2\) to \(b_0^2+v\), by decreasing c in (1). This proves uniformly in the actual conditioning and the degree
\[
 v\ \ge\ \left(\frac{c}{(1+\beta)^2 n}\right)^k \mu(f^2).           \tag{3}
\]
Equivalently the squared norm of the conditional projection of 1 onto this odd polynomial subspace is at most one minus the displayed factor.

### 3. Summing exceptional layers without counting representations

The center step flips on \(X_r\) preserve its law, fix A and multiply S by the product character, as in SEED71qve. For any test G in the stated span use the signed average over these flips to obtain \(G_o\), odd in **every** selected step. Then
\(E[SG]=E[SG_o]\), and \(\|G_o\|_2\le\|G\|_2\).
Do this before fixing H. Oddness of individual test slots here is an algebraic property. The conditional measures at H can be far from center symmetric.

Now fix H and write \(\mathcal P_t\) for the odd polynomial subspace in §2 at its specified subset. Every term of \(G_o\) with exception set J belongs in the conditional Hilbert space to the tensor product of \(\mathcal P_t\) for \(t\notin J\) and unrestricted \(L^2\) for \(t\in J\). Indeed expand the good-slot polynomials and apply the separate center antisymmetrizations. This requires common subsets per step for the terms being summed.

Split the **whole** conditional space of a layer into \(\mathcal P_t\) and its orthogonal complement. This avoids assuming orthogonality of odd and even functions. The constant has squared projection weights \(u_t\le1-\delta_t\) and \(1-u_t\) in these two subspaces, by (3). The sum of the term spaces above lies in the orthogonal sum with at most b factors from the complements. By the conditional product, the squared projection of the constant onto that larger sum is the probability of at most b successes for independent bits with probabilities \(1-u_t\). It is at most the probability in (1) by coupling with the same uniforms. Since S is fixed and has modulus one, this bounds the conditional squared pairing with S divided by \(E[G_o^2\mid H]\) whenever the denominator is positive.

Average by Cauchy and take the supremum over unit tests, extending by continuity. This proves the first bound of (1) since \(E[SG]=E[m_rG]\). Markov applied to the negative exponential of the comparison count proves the second.

## Not done / not checked

**GAP:** There is no estimate on \(\|(I-P)m_r\|_2^2\). In particular, separately small pairings for different small support choices would not imply the same norm bound on their arbitrary linear combinations. To use (1) on a sum one must count the union of the used links at each constrained step. This is a projection estimate with one such support per step, leaving the full one-bit question and the continuum limit open.

## Resume here

A useful improvement would keep the same true-norm pricing for signed responses with many possible positions at a layer, or give a quantitative estimate on the surviving complement for the original Wilson prediction.
