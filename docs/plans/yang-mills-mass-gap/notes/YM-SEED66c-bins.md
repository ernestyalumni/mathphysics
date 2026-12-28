# YM-SEED66c. Finite readings of squared magnitude on two separated lists

## Result

Take the scalar or vector probes of SEED66b in the same unselected SU(2) Wilson law. The j-th reading can use just
\[
   U_j=|X_j|^2/k_j,\qquad
   B_j=\left\lfloor m_j\frac{U_j}{1+U_j}\right\rfloor,
                   \qquad m_j=\lceil R_j\rceil,\quad k_j=1,3 .
\]
Keep the true joint distribution of the bins and the target Y. Given these, draw the probes independently from their **ordinary one-probe marginal laws** restricted to their respective bins. Denote this reconstructed joint law by Q. Under the exterior requirement in §3, for the original joint law P,
\[
 \boxed{\displaystyle
 D_{\rm KL}(P\Vert Q)\le C\sum_j\sigma_j^2,\qquad
 0\le I(X;Y)-I(B;Y)\le C\sum_j\sigma_j^2 .}                        \tag{1}
\]
Here X and B stand for the whole lists. The information still present in the bins must be estimated separately from the error in (1). Section 4 gives its leading term from conditional means on a finite table when the opposite list is binned too. Section 5 gives an exact reduction for angles alone that survives shared raw links.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED62c–66b. This uses the PI's variance calibration and the PI's observation on distinct roots in §5. An author-side reader checked the conditional resampling and the finite statistic. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED51-prediction SEED63-vector SEED64-spacing SEED66-parallel SEED66b-energy
do
    git show 1e9c18b43:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. What needs to be recovered within one bin

Use sides \(4s,8s,8s,8s\), \(M=\lfloor\beta^{1/12}\rfloor\), \(s\ge M^2\),
\(T=\min(s,\lfloor\beta^{1/4}\rfloor)\),
\(R_0\le R\le M^{1/4}\), \(\lfloor M^{71/64}\rfloor\le d\le s\)
and the fixed moment case of SEED66. Put
\[
 b=R^4/\sqrt\beta,\qquad \sigma=R^4/(\beta T),\qquad \tau=R\sigma .
\]
Work at sufficiently large coupling. Omit the probe index for now. For any reading \(\mathcal A\subset\mathcal H_d\) of the raw exterior write \(\mu\) for the ordinary law of the probe, \(l\) for the realized likelihood relative to \(\mu\) and \(u(x)=|x|^2/k\). Set
\[
 v=\operatorname{Var}_\mu(u),\qquad h=(u-\mu u)/v,\qquad
 A=E[U\mid\mathcal A]-EU,\qquad l=1+Ah+e .
\]
Here \(c_0\le v\le C_0\). Use the following inputs of SEED66b (4)–(5) with \(O_p\) denoting a bound in every fixed outer \(L^p\) norm,
\[
 A=O_p(\tau),\qquad \int e^2/(1+l)\,d\mu=O_p(\sigma^2),
                 \qquad |\log l|\le C\beta R^3 .                    \tag{2}
\]
All fixed moments of U are bounded by the probe moment estimates used in SEED66b §1. The conditional moments of each fixed order are also bounded in each fixed outer norm by Jensen.

Allow any deterministic finite partition of the probe space for B. Let \(\mathcal P\) be conditional expectation **in \(\mu\)** given B, and set
\[
 \widehat u=\mathcal P u,\qquad
 \rho^2=\int (u-\widehat u)^2\,d\mu,\qquad
 l'=\mathcal P l,\qquad e'=\mathcal P e .
\]
Averaging here is in the test variable x only. The probability \(l'\mu\) first draws the bin with its conditional law given \(\mathcal A\), then draws the probe from the ordinary law restricted to that bin. Ignore null bins. I claim
\[
 D_{\rm KL}(l\mu\Vert l'\mu)+D_{\rm KL}(l'\mu\Vert l\mu)
                           =O_p(\sigma^2+\tau^2\rho^2).             \tag{3}
\]
By Cauchy, \(\int (e')^2/(1+l')\,d\mu\le\int e^2/(1+l)\,d\mu\). On the set S where both likelihoods lie in \([1/8,8]\), the sum integrand \((l-l')\log(l/l')\) is bounded above by \(8(l-l')^2\). Write
\[
                    l-l'= A(u-\widehat u)/v+e-e' .
\]
Integration over S and (2) give the required bound there.

To check the complement without any lower bound on bin probabilities, SEED66b (5) compares each of \(l\mu,\mu\) to the same Gaussian. This gives
\[
           (l\mu)(E)\le3\mu(E)+4\epsilon,\qquad
           \mu(E)\le3(l\mu)(E)+4\epsilon,\qquad
                       \epsilon=O_p(b^{32})
\]
simultaneously for Borel sets E, taking the larger of the two input errors. Both inequalities hold with \(l'\) too. Indeed they hold on each union of bins with the same error, and averaging an indicator over bins followed by integration of its level sets gives them on all sets. In particular the error is charged just once. Where either likelihood exceeds 8 or falls below \(1/8\), these inequalities by absorption first bound its own mass and the ordinary mass by \(C\epsilon\), then the other mass as well. The log bound in (2) passes to \(l'\), so the complement costs at most \(C\beta R^3\epsilon=O_p(\sigma^2)\) as in SEED66b §2. This proves (3).

### 2. A quantizer without an extra tail charge

For an integer \(m\ge1\) use the bins in the result with m in place of \(m_j\). Write \(y=u/(1+u)\), \(y_0=\lfloor my\rfloor/m\). The left endpoint \(u_0=y_0/(1-y_0)\) of the bin satisfies
\[
     0\le u-u_0=\frac{y-y_0}{(1-y)(1-y_0)}
                                      \le (1+u)^2/m .
\]
This includes the last, unbounded bin. For every fixed \(a\ge1\), contraction of \(\mathcal P\) about \(u_0\) gives
\[
 \|u-\widehat u\|_{L^a(\mu)}\le 2\|u-u_0\|_{L^a(\mu)}\le C_a/m .     \tag{4}
\]
Thus (3) costs \(O_p(\sigma^2+\tau^2/m^2)\). We will use also
\[
 \widehat A=E[\widehat u(X)\mid\mathcal A]-E\widehat u(X),\qquad
               A-\widehat A=O_p(\tau/m^2+\sigma/m).                 \tag{5}
\]
In fact
\[
 A-\widehat A = A\rho^2/v + \int (u-\widehat u)e\,d\mu .
\]
The coefficient is exact by ordinary conditional orthogonality. The second term costs \(O_p(\sigma/m)\) by (2) and
\(\int(u-\widehat u)^2(1+l)d\mu=O_p(m^{-2})\) from (4) and conditional Jensen. Using a bin endpoint in place of the ordinary within-bin mean would require a new coefficient estimate.

### 3. Keep the dependence between all bins

Return to a finite ordered list. Write \(B=(B_i)_{i=1}^N\), \(X=(X_i)_{i=1}^N\). Require
\[
             \mathcal A_i=\sigma(Y,X_{<i},B_{>i})
                           \subset\mathcal H_{d_i}^{(i)} .          \tag{6}
\]
The current bin is **absent**. In particular (6) holds if all other raw probe supports and Y lie in the i-th exterior for each i. For instance, take common \(d=\lfloor M^{71/64}\rfloor\), distances between distinct centers at least \(d+C_\psi\max_i R_i+10\) in periodic maximum norm, and Y supported in the intersection of these raw exteriors as in SEED64 §5. Having only the preceding probes in the exterior does not in general imply (6).

Define the joint laws on probes, bins and Y using the true law P and
\[
              Q(dx,db,dy)=P_{B,Y}(db,dy)
                                    \prod_i\mu_i(dx_i\mid B_i=b_i).
\]
These are ordinary marginal kernels, independent given the joint bins and Y. The draw for i depends only on its own bin. For
\[
                 S_m=\sum_i\big(\sigma_i^2+\tau_i^2/m_i^2\big)
\]
we have
\[
 \begin{split}
 D_{\rm KL}(P\Vert Q)
 &=\sum_i E\,D_{\rm KL}\big(P_{X_i\mid\mathcal A_i,B_i}
                                  \Vert \mu_i(\cdot\mid B_i)\big)\\
 &=\sum_i E\,D_{\rm KL}(l_i\mu_i\Vert l'_i\mu_i)
 \ \le\ C S_m .                                                   \tag{7}
 \end{split}
\]
The first equality uses the conditional chain rule in the given order after B and Y, since the earlier bins are functions of \(X_{<i}\). For the second, use (3) with \(\mathcal A_i\) **before** the current bin. Under \(l_i\mu_i\) and \(l'_i\mu_i\) this bin has the same conditional distribution, so the chain rule averages the within-bin divergence with exactly its true weight. In particular the reverse divergence bound in (3) was not used to change the joint law of preceding probes.

Subtracting and adding the conditional joint law of X given B instead gives
\[
   D_{\rm KL}(P\Vert Q)=I(X;Y\mid B)
        +E_B D_{\rm KL}\left(P_{X\mid B}\ \Vert\
                                \prod_i\mu_i(\cdot\mid B_i)\right).
\]
The first term is the information loss under binning. This proves (1) for \(m_i=\lceil R_i\rceil\). The second term includes the remaining dependence among probes given their bins. If a variable J in \([-1,1]\) is measurable in Y, the decrease in its squared prediction norm is
\[
     E|E[J\mid X]-E[J\mid B]|^2\le 2 I(X;Y\mid B)\le C S_m .
\]
Indeed the difference of the two expectations is bounded by twice the corresponding conditional total variation distance, then apply Pinsker with natural logarithms. No independent sign or branch law is presumed.

### 4. The leading information from finite probabilities

Consider first any target Y in (6). For each i use
\[
  \mathcal F_i=\sigma(B_{<i}),\qquad
  \mathcal G_i=\sigma(B_{<i},Y),\qquad
  P_i=E[\,\cdot\mid\mathcal G_i]-E[\,\cdot\mid\mathcal F_i].
\]
The operator \(P_i\) is an orthogonal projection. By the information chain,
\[
 I(B;Y)=\sum_i I(X_i;Y\mid\mathcal F_i)-
                     \sum_i I(X_i;Y\mid\mathcal F_i,B_i).
\]
Each subtracted term is at most \(I(X_i;\mathcal G_i\mid B_i)\), which is at most \(C(\sigma_i^2+\tau_i^2/m_i^2)\) by (3)–(4) at \(\mathcal G_i\). The current bin comes after the exterior estimate. Apply SEED66b with the actual variance to the first sum, obtaining
\[
        \left| I(B;Y)-\sum_i\frac{\|P_i U_i\|_2^2}{2v_i}\right|
                                                              \le C S_m .
\]
This is a comparison of totals. There is no assertion that replacing the exact past with its bins keeps each prediction unchanged. Equation (5) lets one replace \(U_i\) in this last sum by \(\widehat u_i(X_i)\), since the norm of the projected difference is \(O(\tau_i/m_i^2+\sigma_i/m_i)\) and both projected norms are \(O(\tau_i)\).

One can also eliminate the within-bin means and the continuous variances from this formula. Take the deterministic left endpoint
\[
        T_i^0=\frac{B_i}{m_i-B_i},\qquad
        v_i^0=\operatorname{Var}(T_i^0).
\]
I obtain
\[
 \boxed{\displaystyle
        \left| I(X;Y)-\sum_i\frac{\|P_i T_i^0\|_2^2}{2v_i^0}\right|
                                                              \le C S_m .}  \tag{8}
\]
A constant statistic contributes zero. To check the change of normalization, suppress i and let
\(a=\operatorname{Cov}(T^0,U)/v\),
\(r=T^0-ET^0-a(U-EU)\).
By the pointwise left-endpoint bound in §2,
\[
 |1-a|\le C/m,\qquad \|r\|_{L^q(\mu)}\le C_q/m,\qquad
         \mu r=\mu(rh)=0,\qquad v^0=a^2 v+\mu r^2 .
\]
For either reading \(\mathcal A=\mathcal F_i,\mathcal G_i\), (2) then gives
\[
             E[r\mid\mathcal A]=\int r e\,d\mu=O_p(\sigma/m).
\]
Thus for all sufficiently large m, \(v^0\ge v/4\) and
\[
 \left| \frac{\|P_i T^0\|_2^2}{v^0}
                         -\frac{\|P_i U\|_2^2}{v}\right|
               \le C(\tau^2/m^2+\tau\sigma/m+\sigma^2/m^2).
\]
For bounded m one can instead bound both terms by \(C\tau^2\). For the first term this uses a uniform positive lower bound on \(v^0\) for each fixed \(m\ge2\). The sets \(u<1/(2m)\) and \(u>m\) have probabilities bounded below under the ordinary law by the lower Gaussian event comparison in SEED66b (5), since \(c_R\) is bounded above and away from zero. Their bin endpoints are 0 and \(m-1\), respectively. The case \(m=1\) is immediate. This proves (8) with (7).

Now let Y be a second probe list with bins C. Require (6) also for the Y list with target X. It suffices to impose the full support margins of §3 throughout the union. Then
\[
      0\le I(X;Y)-I(B;C)\le C_1(S_m^{X}+S_m^{Y})
\]
by (7) on the first side with target Y and on the second with target B. Formula (8) holds for \(I(X;Y)\) with the combined error and \(\mathcal G_i=\sigma(B_{<i},C)\), by applying §4 to \(I(B;C)\). All entries of this leading sum are determined by the probability table of \((B,C)\). The term for i uses the complete conditional expectation of \(T_i^0\) on that finite table.

For a smaller set of statistics \(f_j(B_{<i},C)\), center each by its actual conditional mean given \(B_{<i}\), calling the resulting variables \(g_j\). Put \(G_{jk}=E[g_jg_k]\), \(a_j=E[g_j T_i^0]\), and let Q' project onto their span. Then
\[
          \|P_iT_i^0\|_2^2
             =a^{\mathsf T}G^\dagger a+
                                  \|(P_i-Q')T_i^0\|_2^2 .         \tag{9}
\]
This is the PI's orthogonal projection identity with the Moore–Penrose inverse. The range of Q' lies in the range of \(P_i\). All joint atom indicators residualized this way span the latter range, including when some probabilities are zero. A smaller regression must pay the last term separately. There is no bound here on the effort to form the table, whose dimensions can grow exponentially with list size.

### 5. What survives overlap

For vector probes at distinct roots, suppose Y is invariant under independent site gauge transformations at those roots. A framed face \(g_x U_f g_x^{-1}\) transforms by conjugation at its own root, since the gauge factors at every other vertex cancel in the product. This remains true if its path passes through other roots or if two probes share faces. The ordinary Wilson law is invariant under all these transformations. Average bounded joint tests over independent site Haar at the roots. Conditional on Y and the radii, the nonzero vectors therefore have independent uniform directions on their two-spheres. The zero vectors stay zero. In particular
\[
           I((V_i)_i;Y)= I((|V_i|^2/3)_i;Y).
\]
Earlier directions can also be discarded when predicting a later squared magnitude given past vectors and Y. This exact observation alone says nothing about the dependence among radii. Even invariant earlier radii can reveal the inner links needed for the integration by parts underlying (2).

## Not done / not checked

**GAP:** Equations (7)–(8) use the true law of the bins. An upper bound on the leading energy still needs the joint bin probabilities. At the largest \(R\asymp M^{1/4}\) and \(T\asymp M^3\), the replacement error with \(\lceil R\rceil\) bins per probe is \(O(NM^{-28})\) for N probes. The old total information bound is \(O(NM^{-55/2})\). A full physical face may exceed both budgets. Overlap, ignored interface variables, corner terms and the two trace tails remain open. Keep the issued cutoff first and the same outer returns. No continuum mass-gap inference follows.

## Resume here

At a fixed finite set of centers, bound the energy in (8) by an actual Wilson calculation with the original joint table. Check the orthogonal remainder in (9) before using a smaller list of features. For denser centers one needs a replacement for the raw exterior hypothesis, even after exact removal of the angles.
