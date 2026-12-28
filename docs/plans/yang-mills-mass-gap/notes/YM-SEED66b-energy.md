# YM-SEED66b. Information gained from an exterior reading and the change in predicted squared magnitude

## Result

Use a scalar \(X=H_n\) or the vector \(X=V\) of SEED66, of dimension \(k=1\) or \(3\), in its ordinary finite Wilson law. Keep all its scale conditions, including \(d\ge\lfloor M^{71/64}\rfloor\), and let \(\mathcal F\subset\mathcal G\subset\mathcal H_d\) be two readings of the same raw exterior. For a reading \(\mathcal A\) put
\[
       U=\frac{|X|^2}{k},\qquad A_{\mathcal A}=E[U\mid\mathcal A]-EU,
             \qquad D=E|A_{\mathcal G}-A_{\mathcal F}|^2 .
\]
The prediction \(E[U\mid\mathcal A]\) is the conditional second moment per component, without a Gaussian approximation. With \(c=c_R\) the deterministic variance parameter of the probe, I obtain
\[
 \boxed{\displaystyle
 \left| I(X;\mathcal G\mid\mathcal F)-\frac{kD}{4c^2}\right|
                 \le C\sigma^2,\qquad
          \sigma=\frac{R^4}{\beta T},\quad \tau=R\sigma.}           \tag{1}
\]
Consequently the two square roots differ by at most \(C\sigma\). The coefficient in (1) is fixed by the radial Gaussian variance derivative. The proof compares the two conditional laws directly. Subtracting the separate leading-order entropies with their separate errors from SEED66 would only give an error of order \(\tau\sigma\).

For a list of probes whose previous entries and target Y are jointly exterior at each step, the conditional information chain gives
\[
 \boxed{\displaystyle
 \left|I((X_i)_i;Y)-
             \sum_i k_i D_i/(4c_i^2)\right|
                    \le C\sum_i\sigma_i^2.}     \tag{2}
\]
Here \(D_i\) uses the increase in prediction from adding Y **after** the true preceding entries. Section 4 gives the precise hypothesis.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED62c–66. The PI supplied the actual-variance orthogonalization, including an independent derivation for the SEED65 range. We apply it to SEED66 and retain a nonnegative remainder in §5. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED62c-information SEED63-vector SEED64-spacing SEED65-band SEED66-parallel
do
    git show 76726bbee:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. An observable representative of the signed term

On the \(4s,8s,8s,8s\) torus with \(M=\lfloor\beta^{1/12}\rfloor\), \(s\ge M^2\), \(T=\min(s,\lfloor\beta^{1/4}\rfloor)\), take the smaller interior allowed by SEED66, \(R_0\le R\le M^{1/4}\). Write \(\mu\) for the ordinary law of X, \(G_k=N(0,c I_k)\), \(j(x)=(|x|^2-kc)/(2c^2)\), and \(b=R^4/\sqrt\beta\). Denote by \(l_{\mathcal A}\) the conditional density of X given \(\mathcal A\), relative to \(\mu\). Use the moment range and \(O_p\) norm convention of SEED66. The proof below needs only fixed orders for (1)–(2). In this section let \(\mathcal H=\mathcal H_d\).

By SEED66 the signed variable \(\Gamma_d\) satisfies
\[
 \Gamma_d=O_p(\tau),\qquad
 \left(\int\frac{|l_{\mathcal H}-1-\Gamma_d j|^2}{l_{\mathcal H}+1}
                                                   d\mu\right)^{1/2}
                                                       =O_p(\sigma).
\]
Integrate the numerator before squaring against \(u(x)=|x|^2/k\). The relative Cauchy cost is the displayed error times
\((\int u^2(l_{\mathcal H}+1)d\mu)^{1/2}=O_p(1)\)
by the mixed component bounds of SEED62 §1. The ordinary polynomial comparison of SEED62c §3 or SEED63 §4 gives
\[
          \mu(uj)=G_k(uj)+O(b)=1+O(b),\qquad
          \mu(j^2)=k/(2c^2)+O(b).
\]
Indeed the variance of \(|x|^2\) under \(G_k\) is \(2kc^2\). Since \(b\tau\le C\sigma\), this proves
\[
              A_{\mathcal H}=\Gamma_d+O_p(\sigma).                 \tag{3}
\]
This equation uses the sum of the two retained parts of SEED66. It does not evaluate either part separately.

For the relative square use the **actual** centered statistic and its variance. Put
\[
       v=\mu[(u-\mu u)^2],\qquad h=(u-\mu u)/v .
\]
From the same polynomial comparisons \(\mu u=c+O(b)\) and \(v=2c^2/k+O(b)\), bounded away from zero for sufficiently large coupling. Thus
\[
 |h(x)-j(x)|\le C b(1+|x|^2),\qquad
                   \mu h=0,\qquad \mu(h^2)=1/v .
\]
We can replace \(\Gamma_d j\) by \(A_{\mathcal H}h\) in the relative square-root norm at cost \(O_p(\sigma)\), using (3), \(b\tau\le C\sigma\) and bounded ordinary fourth moments. Define
\[
 e_{\mathcal A}=l_{\mathcal A}-1-A_{\mathcal A}h,\qquad
 B_{\mathcal A}^2=
       \int\frac{|e_{\mathcal A}|^2}{l_{\mathcal A}+1}\,d\mu,\qquad
                         \int h\, e_{\mathcal A}\,d\mu=0 .
\]
The last equality is exact since \(\int h(l_{\mathcal A}-1)d\mu=A_{\mathcal A}/v\). For every subreading \(\mathcal A\subset\mathcal H\),
\[
      A_{\mathcal A}=O_p(\tau),\qquad
      B_{\mathcal A}^2\le E[B_{\mathcal H}^2\mid\mathcal A],\qquad
      B_{\mathcal A}=O_p(\sigma).                                  \tag{4}
\]
Indeed \(A_{\mathcal A}=E[A_{\mathcal H}\mid\mathcal A]\), and \(l_{\mathcal A}\) can be taken to be the conditional expectation of \(l_{\mathcal H}\) in the exterior variable, with integration in x against the fixed \(\mu\). Apply conditional Cauchy to the numerator with weight \(l_{\mathcal H}+1\), then integrate. The estimate holds for the true subreading law even if the subreading involves nonlinear functions of the exterior.

### 2. Two likelihoods in the same original law

The event estimate for the raw exterior descends to each reading,
\[
  \tfrac12 G_k(E)-\epsilon_{\mathcal A}
      \le\int_E l_{\mathcal A}\,d\mu
      \le\tfrac32G_k(E)+\epsilon_{\mathcal A},
              \qquad \epsilon_{\mathcal A}=O_p(b^{32}).            \tag{5}
\]
Use the conditional expectation of the error in SEED62c (5) or SEED63 (10), enlarged to cover the ordinary law as well. Check first on a countable generating algebra of Borel sets and pass by monotone approximation. This permits random sets chosen from both likelihoods. Also \(|\log l_{\mathcal A}|\le C\beta R^3\) by the same raw spatial support bound as SEED62c (8) and positive mixing.

Write \(l_0=l_{\mathcal F}, l_1=l_{\mathcal G}\), \(r_i=l_i-1\), and similarly \(A_i,B_i,e_i,\epsilon_i\). Let S be the set where both densities are in \([1/8,8]\). The complement has mass at most \(C(\epsilon_0+\epsilon_1)\) for each of \(\mu,G_k,l_0\mu,l_1\mu\). For example on \(l_i>8\), (5) and the ordinary lower bound imply that the conditional mass is at most three times the ordinary mass plus \(4\epsilon_i\), and the ordinary mass at most one eighth the conditional mass. On \(l_i<1/8\) exchange the two laws. The Gaussian lower bound on either law then controls the Gaussian mass, and the remaining law follows from its upper bound.

The conditional KL divergence for the two realized readings is
\[
    K=\int [l_1\log(l_1/l_0)-l_1+l_0]\,d\mu .
\]
Off S its nonnegative integrand costs at most \(C(1+\beta R^3)(\epsilon_0+\epsilon_1)\) after integration. Its outer norm is \(O(\sigma^2)\), since \(b\le M^{-5}\), \(\beta R^3\le CM^{51/4}\), \(\sigma\ge c_1 M^{-15}\). On S Taylor's formula with bounded third derivatives gives
\[
 \left|l_1\log(l_1/l_0)-l_1+l_0-\tfrac12(r_1-r_0)^2\right|
                         \le C(|r_0|^3+|r_1|^3).
\]
The integrated cubic on S is bounded by \(C(B_i^2+|A_i|^3)\) for each i, by splitting at \(|r_i|=2|A_i h|\) and using \(|r_i|\le7\) and \(\int_S(r_i-A_i h)^2 d\mu\le 9 B_i^2\). Here the ordinary third absolute moment of h is bounded. These cubic terms have outer norm \(O(\sigma^2+\tau^3)=O(\sigma^2)\) since \(R^2\tau\le C\).

### 3. Orthogonality removes the mixed price

Write \(\Delta=A_1-A_0\), so \(E\Delta^2=D\). The quadratic approximation on the common good set S gives
\[
 \int_S(r_1-r_0)^2d\mu
    =\Delta^2\int_S h^2d\mu+
      2\Delta\int_S h(e_1-e_0)d\mu+\int_S(e_1-e_0)^2d\mu.
\]
By the exact identities of §1 the mixed integral equals its negative over the bad set. This matters because the direct Cauchy bound on S would give an error of order \(\sigma\sqrt D\) in expectation. On \(S^c\) use
\[
          |e_1-e_0|\le l_1+l_0+|\Delta|\,|h|.
\]
The fixed fourth moment of h under the marginal is bounded, and its second moment under either reading is \(O_p(1)\) by conditional Jensen on a fixed fourth moment of X and the higher mixed bounds. Therefore
\[
 \int_{S^c} h^2d\mu+
 \int_{S^c}|h|(l_1+l_0)d\mu=O_p(b^{16})
\]
by Cauchy and the exceptional masses from (5). This controls both the mixed term and the missing part of the leading square at total cost \(O_p((\tau+\tau^2)b^{16})\). Keeping the nonnegative last integral gives the identity
\[
 \boxed{\displaystyle
  K=\frac{\Delta^2}{2v}+
         \frac12\int_S(e_1-e_0)^2d\mu+
        O_p\big(\tau^3+(1+\beta R^3)b^{32}
                     +(\tau+\tau^2)b^{16}+\sigma^2\big).}           \tag{6}
\]
The \(\sigma^2\) in this display comes from the cubic estimate on S. All the other errors fit that scale. The explicit integral is at most \(18(B_0^2+B_1^2)=O_p(\sigma^2)\) by (4). Finally \(1/(2v)=k/(4c^2)+O(b)\) and \(b\tau^2\le C\sigma^2\) since \(bR^2\le C\). Thus
\[
                      K=\frac{k\Delta^2}{4c^2}+O_p(\sigma^2).
\]
The tower property identifies \(EK=I(X;\mathcal G\mid\mathcal F)\), proving (1). The same comparison with the trivial initial reading sharpens the one-exterior entropy estimate when the leading term is expressed in terms of the actual conditional second moment.

For a geometric example let \(\mathcal F=\mathcal H_{d_2}\), \(\mathcal G=\mathcal H_{d_1}\), with \(\ell\le d_1\le d_2\le s\). Then D is both the squared norm of the difference of predictions and the drop in squared norm as the raw exterior recedes. With a partition of the annulus, the D values telescope by orthogonality. For total information across that annulus one can apply (1) to the two endpoints directly. Applying it separately to each part would incur separate errors.

There is also a fixed-pair consequence. For two exterior readings, choose one fairly and sample its conditional law of X. As in SEED63 (11), the expected squared posterior sign for the realized pair is \(\tfrac12\int(l_1-l_0)^2/(l_1+l_0)\,d\mu\). On S replace \(1/[2(l_1+l_0)]\) by \(1/4\), at integrated cost bounded by C times the same two cubics. Off S the integrand is at most \((l_1+l_0)/2\). Orthogonality as above gives
\[
                         G_{\rm pair}=\frac{(A_1-A_0)^2}{4v}
                                                       +O_p(\sigma^2).
\]
This last computation needs no nesting. For two independent copies of the same reading the average leading term equals \(EA_1^2/(2v)\).

### 4. A list with a common target

Take a finite ordered list \(X_1,\ldots,X_N\) of the allowed probes on the same issued field. Let
\[
       \mathcal F_i=\sigma(X_{<i}),\qquad
       \mathcal G_i=\sigma(X_{<i},Y),\qquad
       \mathcal G_i\subset\mathcal H_{d_i}^{(i)}
\]
for admissible distances \(d_i\) at each step. The earlier probe supports and Y must obey this **joint** condition. Put \(U_i=|X_i|^2/k_i\),
\[
   D_i=E\left|E[U_i\mid\mathcal G_i]-E[U_i\mid\mathcal F_i]\right|^2,
     \qquad B=\sum_i \frac{k_iD_i}{4c_i^2},\qquad S_*=\sum_i\sigma_i^2 .
\]
Here \(\sigma_i\) is the error scale of probe i. The parameters can vary within the common uniform ranges. The information chain rule and (1) give
\[
              |I((X_i)_i;Y)-B|\le C S_* .
\]
This is (2). The same bound holds using the true coefficients \(1/(2v_i)\) in B. There is no charge for the separate information about the past in this comparison.

At \(R\asymp M^{1/4}, T\asymp M^3\) the previous uniform price is \(O(NM^{-55/2})\) and the residual sum here is \(O(NM^{-28})\). Thus when \(N=o(M^{28})\) and the geometry fits, vanishing information is equivalent to \(\sum_i D_i\to0\) under those scales. The general estimate \(D_i\le C\tau_i^2\) alone reproduces the previous sufficient size. No new decay of \(D_i\) has been assumed.

### 5. A positive remainder and a one-sided improvement

The upper error in (1) has scale \(\sigma^2\). For the lower error one can use only the true second moment and the third-order price. Write \(\Psi(a,b)=a\log(a/b)-a+b\) for positive arguments. For the same two realized readings set
\[
 z_0(x)=\Delta h(x),\qquad z(x)=\max(-1,\min(1,z_0(x))),\qquad
       J=\int\Psi(l_1,l_0 e^z)\,d\mu\ge0 .
\]
The second argument in J is intentionally unnormalized. On the whole space,
\[
 \boxed{\displaystyle K=\frac{\Delta^2}{2v}+J+O_p(\tau^3),
                       \qquad J=O_p(\sigma^2).}                    \tag{7}
\]
Indeed exact subtraction gives
\[
 K-J=\int[(l_1-l_0)z-l_0(e^z-1-z)]\,d\mu .
\]
In the first term replace z by \(z_0\) and in the second replace \(e^z-1-z\) by \(z_0^2/2\). The errors are bounded pointwise by \(C(l_0+l_1)|z_0|^3\), using Taylor on the unit interval and the polynomial bound outside. The integrated error is \(O_p(\tau^3)\) by the fixed conditional moments and \(\Delta=O_p(\tau)\). The resulting first integral is \(\Delta^2/v\) exactly. The second uses
\[
       \int l_0 h^2\,d\mu=\frac1v+O_p(\tau).
\]
To see this, substitute \(l_0=1+A_0 h+e_0\). The cubic moment is bounded, and the contribution of \(e_0\) costs at most \(B_0(\int(l_0+1)h^4\,d\mu)^{1/2}=O_p(\sigma)\) by (4). This proves the first assertion, and the calibrated estimate of §3 proves the second.

Thus \(I(X;\mathcal G\mid\mathcal F)\ge D/(2v)-C\tau^3\). The sum of these lower bounds uses the same conditioning as (2). For \(N\) probes, the gap between the actual information and \(\sum_i D_i/(2v_i)\) equals \(\sum_i E J_i\) up to \(C\sum_i\tau_i^3\). Reducing this latter error by retaining v does not remove the nonnegative terms.

## Not done / not checked

**GAP:** A separate estimate on the actual prediction differences is needed to improve the list budget. An indicator of a rare event or a fitted finite regressor need not exhaust the conditional second moment. The exterior hypothesis can fail for overlapping probes or a target Y that discloses inner links. The full interface, conditional corner, approximation and tail estimates remain open. Keep the issued cutoff first, then the same outer returns. No physical continuum gap conclusion follows.

## Resume here

Compare the increase in predicted squared magnitude with a projection onto a finite list of actual exterior statistics. The error must include all remaining predictor directions. Conditioning on more probes can change both terms of the difference.
