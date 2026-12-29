# YM-SEED71qvzxnw. Fixed exponents below three halves by retaining the fifth Jacobian score

## Claim and conventions

**Conjectured**, conditional on the following paper **Source-claims**. Uppercase suffixes refer to SEED71qvzx followed by that suffix. NV denotes the companion *Further high-shell coefficients with a quartic Jacobian*. The substantive inputs are its signed Gaussian estimate (1), NA §§4–8, NL (1), NP, NR, NS, NT and the antecedents of NK, NO and NU. For the ordinary integral we also use the placement estimate NI with MD, the information estimate NF and the secant argument R398. Read the prior notes in the local history at 5c25e293a, including NV at that commit and NU at e0ad583c6. For example

~~~sh
git show 5c25e293a:docs/plans/yang-mills-mass-gap/notes/YM-SEED71qvzxnv-centered-rooted-coefficients.md
git show e0ad583c6:docs/plans/yang-mills-mass-gap/notes/YM-SEED71qvzxnu-thermal-count-and-density.md
~~~

**Evidence.** Fixed-order derivation below, with a separate one-loop calculation for an extra band at the end. We distinguish statements in earlier exponent ranges from uses of their proofs. In particular, the extension below assumes NV and the underlying paper estimates. It uses no uniformity in the order of an expansion.

Use the ordinary four-dimensional periodic SU(2) Wilson integral with unit quaternion price \(1-\operatorname{Re}U_f\), coupling t and product probability Haar. Set
\[
 \begin{gathered}
  L=\log t,\quad \lambda=t^{-1/2},\qquad
  0\le\sigma<1,\quad \alpha=1+\sigma/2,\qquad b=\lfloor t^\alpha\rfloor,\quad
  d=b^{-1}\asymp\lambda^{2+\sigma},\quad\theta=d/\lambda,\\
 0<3\tau<1-\sigma,\qquad c=\sigma+\tau,\quad\zeta=\sigma+3\tau,\qquad
 R=\lambda^\zeta,\quad r=\lambda^{1+c}.
 \end{gathered}                                                       \tag{1}
\]
All exponents are fixed before taking t large. The symbol \(\ll\) means a positive power margin and \(O_L\) allows fixed logarithmic factors. On \(b\le N_i\le2b\) take exactly the periodic product chart and thresholds NK (3), unselected at every allowed constant angle a, with \(J=12\). Thus
\[
  U'_{x,i}=g_x e^{v_{x,i}} e^{a_i} g_{x+i}^{-1},\quad
  v=\lambda(x+y),\quad x=z+m,\qquad
  \|z\|_\infty<\epsilon\theta,\quad\|m\|_\infty<R L^{12},
  \quad\lambda\|y\|_\infty<c_*R .
\]
The three mean-zero co-closed bands S, M and H are respectively below r, from r up to R, and at or above R in the maximum chord frequency. The tuple a obeys \(\max_i N_i|a_i|<.55\pi,\ b\,{\rm dist}(a,\mathcal C)<\kappa\) for the collinear cone. Gauge velocity is pinned as in NK. Keep the twelve angle columns. Use \(V=tS_a(v)-j_a(v)\), with j the full log volume density. Write \(\Psi,\Phi\) for successive negative log integrals over H and M, \(E_H\) for high expectation at x, and E for the subsequent middle expectation at z. The angle is fixed in both. Let D be the positive Laplacian, \(G=P_H D^{-1},\ A=G^{1/2}\). Derivatives of V and its marginals are in scaled coordinates, derivatives of j in v. Grade counts powers of \(\lambda\) with \(a/\lambda^2\) frozen.

**Result under these inputs.** The three conditional curvatures and half-cutoff estimates of NA (3) hold at (1). With the reference hypotheses of §7 this yields the weighted count NO (1) through every fixed \(\alpha<3/2\) in (1). The proof pays for the higher grades by increasing the finite stopping order. In the nonpolynomial remainder it uses one further Taylor term of the gradient, including the quintic log-Jacobian contribution. We do not assume a fifth-order rooted Jacobian bound on arbitrary inputs.

### 1. Choice of stopping order and two levels of accuracy

Choose a fixed integer \(N\ge7\) with
\[
          (N+1)(1-\zeta)+2\zeta\ge 6 .                               \tag{2}
\]
For example \(N=\max(7,\lceil 1+4/(1-\zeta)\rceil)\) suffices. True polynomial branches of grade above N will cost \(O_L(\lambda^6)\). In formulas \(C_{\le4},H_{\le4}\) are the complete projected gradient and Hessian formal coefficients through grade four as in NS. The displayed terms of NA (13), with \(Q_a\) kept exact, are denoted by \(\mathcal P\).

The two estimates below are proved in their displayed order.
\[
 \begin{split}
 \|\Psi''-H_{\le4}\| &\lesssim_L \lambda^4R+\lambda^5
                              &&\text{at each allowed }x,\\
 \|E(\Psi'-C_{\le4})\|_\infty+
 \|E(\Psi''-H_{\le4})\| &\lesssim_L \lambda^5R+\lambda^6
                              &&\text{if }\|Em\|_\infty\le\epsilon\theta .
 \end{split}                                                        \tag{3}
\]
The first bound provides the middle curvature and the mixed row used in the later variance calculation. Only the second bound uses the joint moment estimates of NR and NT. In the first row both test slots belong to S plus M. The second Hessian bound will also work on that space, although only the soft slots are needed.

For the high conditional use NS §1. Its strict powers are \(\lambda\ll R,\ \lambda R\ll r,\ d\lesssim\lambda^2\). In particular \(V''_{HH}\succeq D/2\), the centered linear tails and conditional Poincaré bound NP (3) hold, and with \(\mathcal U=\nabla_y V-Dy,\ B=G\mathcal U\),
\[
 \|E_Hy\|_\infty+\sup_i\|B_i\|_{L^p(E_H)}\lesssim_L\lambda,\qquad
 \sup_i\|(G U_1(Y))_i\|_{L^p}\lesssim_L1                             \tag{4}
\]
for every fixed p. Here \(U_1(Y)=P_H S_3[x+Y,x+Y,\cdot]/2\) and Y is any single Ornstein–Uhlenbeck interpolation of y with independent covariance G Gaussian input. In brief, the NS bootstrap on the second moments of B uses two integrations by parts to bound the entrywise second-moment discrepancy by \(O_L(\lambda R+\lambda^2+\sup_i E_H B_i^2)\). The leading high cubic output has centered cost \(O_L(1)\) by its Hilbert–Schmidt estimate. Translation removes its Gaussian mean. The grade-two output after G costs \(O_L(1/R)\), by centering and using \(E_H y_i y_j y_k=O_L(R)\) in the temporary region. The remaining price is \(O_L(\lambda^3/R^2)\) including its power. This closes (4) since \(\lambda\ll R\). The fixed polynomial stopping order permits removal of the high boundary by the same inner cutoff, even for powers of the volume depending on N. Here and below a component estimate in (4) is used under sums with deterministic weights.

### 2. Terminal charges and the variance derivative

Use the high Gaussian inverse Ornstein–Uhlenbeck operator \(\mathcal R\) with constants removed. For polynomials f, define \(\mathcal B f=\nabla\mathcal R f\cdot G\mathcal U\). Up to the superpolynomial cutoff errors NN (3) reads
\[
 \begin{split}
 E_H f&=E_\gamma f-E_H\mathcal B f,\\
 {\rm Cov}_H(f,g)&= E_H\langle\nabla\mathcal R f,G\nabla g\rangle-
                                  {\rm Cov}_H(\mathcal B f,g).
 \end{split}                                                        \tag{5}
\]
All derivatives here act on y. At ordinary vertices use high scores, original covariance inputs modulo constants in y, and direct means as specified below. Split \(\mathcal U\) into its retained polynomials and a remainder \(\mathcal U_*\). A branch stops on exceeding grade N or **immediately** upon insertion of this remainder. In particular the remainder is evaluated at the actual y. It never enters an interpolation and is differentiated at most once. Only one connected join occurs on a covariance branch. The two soft or low tests are deterministic. One projected coordinate has logarithmic first norm.

For a terminal with ordinary vertices of grades \(j_i\), total grade n, and v vertices of which \(v_1\) have grade one, the basic charge of NP (11) is
\[
   \lambda^n R^{-2(v-1)+v_1}=
   \lambda^n R^{2-n+\sum_{j_i\ge2}(j_i-2)}.                          \tag{6}
\]
A fifth-grade determinant vertex with a guaranteed high incident slot will additionally cost at most \(O_L(1/R)\) by §4. Its net gain in the exponent in (6) is therefore at least two. Thus all ordinary terminals above N fit (2). To recall the proof, each G costs first norm \(O_L(R^{-2})\). A grade-one cubic with at least two nonrandom slots can place a first difference on those slots by its finite stencil and vanishing at joint zero. The gain is R on a low input, a G kernel, or an A kernel. A kernel between two cubic vertices may take differences at both ends. An unmarked terminal cubic with two free fields uses (4) on its outgoing G, even with an opposite difference by differencing its two output entries. Its two inputs still have the same interpolation until a derivative hits it. This pays \(O_L(1)\) versus an allowance \(R^{-1}\), or 1 when the opposite difference is present. An isolated mean cubic with a mark and two free inputs cannot be a stopped ordinary branch of grade above N. In a stopped covariance the two Poincaré gradients consume an input in each component, so an isolated marked cubic has two nonrandom slots there as well. The rooted sums, Hölder at fixed orders, and two counting norms along a marked path are exactly those of NP §4. The number of vertices and required moments may depend on \(\sigma,\tau\).

Suppose now the remainder satisfies
\[
      \|\mathcal U_*\|_\infty+\|\nabla_y\mathcal U_*\|_{\rm op}
                              =O_L(\Lambda)
\]
in fixed moments. If the other vertices have total grade m, a stopped branch containing it costs
\[
                        O_L\big(\Lambda(\lambda/R)^m\big).           \tag{7}
\]
Indeed there is one more vertex and one more explicit G compared with the count for m alone. For a covariance the two trees have two fewer inverse powers of R compared with one connected tree. Use conditional Poincaré on each component, which inserts one A of norm \(1/R\) per component. When a derivative lands elsewhere, \(\mathcal U_*\) uses its maximum norm at a leaf. When the derivative lands on it, the differentiated component ends in
\[
                 A(\nabla_y\mathcal U_*)^*G w
\]
where the other factors give the input vector w along the marked path. Schur estimates use just the counting norm at this end. The undifferenced cost is \(O_L(\Lambda/R^3)\|w\|_2\) in the moment calculation. A difference at the preceding vertex acts on G and reduces this cost to \(O_L(\Lambda/R^2)\|w\|_2\). No difference of the remainder and no rooted row bound on its derivative is required. When a derivative instead reaches a hanging cubic, that vertex now has an incoming edge and the derivative slot, so the ordinary stencil proof applies. These arguments are valid also for joint moment bounds by applying Hölder and Jensen to the conditional moments before taking the middle average. Neither a maximum over high inputs of the middle variable nor a derivative of its law is taken.

In a coordinate mean the first possible such branch comes from the grade-one cubic, hence \(m\ge1\). The grade-zero score has no high dependence by the frequency split. In a general Hessian mean one likewise has \(m\ge1\). For two soft marks \(m\ge2\) because the grade-one direct Hessian has no high dependence by \(2r<R\). In a covariance the two initial grades are both positive, so \(m\ge2\) whether or not a join has occurred. In particular, merely keeping \(\Lambda=\lambda^5\) in the joint calculation would leave \(\lambda^6/R,\lambda^7/R^2\) at the coordinate and soft Hessian. To use (7) alone for those two rows one needs \(\Lambda(\lambda/R)\ll\theta r^2,\ \Lambda(\lambda/R)^2\ll d^2\). The replacement by \(\Lambda=\lambda^6\) below even gives \(o(\lambda^6)\) on every such branch.

### 3. First pass at fixed x

Use the original NP polynomials through grade four in the inserted scores and covariance inputs, the direct Hessian mean through six in the action and four in j. No coordinate estimate is needed in this pass. NP (7)–(8) as justified in NS §2 give \(\Lambda=\lambda^4R\), also the high gradient cost of the covariance input error. The scaled direct determinant Hessian error is \(O_L(\lambda^4R)\).

For any counting-unit low h the conditional standard deviation of the grade-one score including its power is \(O_L(\lambda)\). Indeed Poincaré gives \(\lambda\|A S_3[h](x+y)\|_2\) in second probability norm. The centered cost uses \(\|A S_3[h]A\|_{\rm HS}\lesssim_L1\) by the inverse-fourth sum. The mean costs \(O_L(1)\) before the power by \(\|A\|\le1/R,\ \|x+E_H y\|_\infty\lesssim_L R\). Higher terms of the actual score have conditional standard deviation \(O_L(\lambda^2/R)\) by the gradient bound in NS §1, which applies to either low or high second slot. Thus replacing both covariance inputs costs \(O_L(\lambda^5)\) since their errors have standard deviation \(O_L(\lambda^4)\). Formula (7) also costs at most \(O_L(\lambda^5)\).

Through grade four the scalar Gaussian answer is complete. From grade five onward use NV (1) for the retained sum through N. The Hessian price is \(O_L(\lambda^5 R+\lambda^6)\). This proves the first line of (3). In particular
\[
 \begin{split}
  \Psi''|_M &\asymp D|_M,\\
  \|P_M(\Psi''-\mathcal P)P_S\|
  &\lesssim_L \lambda^2dR+\lambda^4R^2+\lambda^4R+\lambda^5
                                         \ll\lambda dR .             \tag{8}
 \end{split}
\]
For the first line use NK (5) with the general remainder after grade three bounded by \(O_L(\lambda^4)\ll\lambda^2R^2\), and \(\lambda R/r\ll1\). For the second use NP (15), including translation for the x-independent fourth coefficient. The last two terms have strict margins \(1-\sigma,\ 2-\sigma-\zeta\). The mixed estimate uses the signed Gaussian result already at fixed x. The older unsigned \(\lambda^6/R^2\) would be too expensive here.

### 4. A fifth-order determinant vertex with one high slot

Now suppose \(\|\mu\|_\infty\le\epsilon\theta,\ \mu=Em\). We use (8) for the middle linear tails. They give the NR (4) estimate \(\|v_q\|_\infty=O_L(\lambda q+d)\) on each sharp dyadic piece, in all fixed joint moments, by the inverse diagonal and the sharp projection of the means. Here the high mean uses (4) and \(\lambda\ll R\). The full complement inverse is the one already justified in NK. The Taylor bounds below follow from the **proofs** of NR §§1–3 and NT §§1–3.
\[
  \begin{split}
  \|j_a'(v)-j'_{\le4}(v,a)\|_\infty&=O_L(\lambda^5),\\
  \|j_a''(v)-j''_{\le3}(v,a)\|_{\rm op}&=O_L(\lambda^4).
  \end{split}                                                       \tag{9}
\]
Degrees inside these derivatives count v once and a twice. To make the extension explicit, the short traces in NR use (4) there and the two-sided inverse bounds NR (5)–(7). Terms with four remaining deltas cost \(O_L(\lambda^4)\) in the Hessian, and with five deltas \(O_L(\lambda^5)\) in the gradient using also NT (5). In the Hessian keep the mixed \(av\) at weight three, and in the gradient keep \(av^2,a^2\) at weight four. For length-five traces use the largest field or kernel scale as in NR (9) and NT §3. With an angular delta the Hessian error costs \(O_L(d(\lambda q+d)^2/q)\) and the gradient error \(O_L(d(\lambda q+d)^3/q)\). These fit (9) since \(d\lesssim\lambda^2,\ d\lesssim q\). With no angular delta retain the pure cubic or quartic respectively, as well as the origin mark coefficients. Changing an origin mark by \(O_L(\lambda)\) costs the required extra power. This uses only the stated joint shell bounds and the chart inverse. In particular the Hessian remainder is unsigned and the gradient and Hessian truncations differentiate consistently.

For the inserted and covariance scores retain **through grade five**, both for the action and the determinant. Modulo high-independent terms the additional determinant vertex is a sum of terms from \(j_5\), the fifth derivative at zero, and mixed terms with at most four ordinary slots. At an insertion there is the outgoing H projection, and in a covariance input each term kept must have a high leg. Terms independent of y in that input can be discarded at the outset. Each high leg at a retained vertex remains high when used by an interpolated derivative, pairing or Poincaré end, since all are projected to H. For direct means we continue to use the determinant only through grade four.

For \(j_5\) the rooted price with a high slot is \(O_L(1/R)\). More precisely when a specified high slot is carved into a shell of radius s the price is \(O_L(1/s)\) on that support. The local term and all cycles with at most four inverse-order kernels cost \(O_L(1)\). In a five-line cycle with five inverse-order kernels each slot occurs singly. At the specified slot one adjacent kernel has radius at least a fixed multiple of s, by Fourier conservation before taking absolute values. Dyadically split the kernels. Opening the cycle at a smallest-scale line as in NR (8) gives
\[
                  O_L\left((\min_i s_i)^4\prod_i s_i^{-1}\right)
                                 \ \lesssim_L\ 1/s .
\]
This is a root bound at **any** slot once impossible assignments are deleted. In a true terminal the slot need only be in H, so apply the same test with threshold R. In a Gaussian branch use the largest incident high scale. In particular this argument does not extend to the direct uncontracted determinant mean on completely low slots.

### 5. Second pass under the temporary middle mean bound

For coordinates take the direct action through five, for Hessians through six, and keep the two direct determinant errors \(D_1,D_2\) of NS (2). The action errors cost \(O_L(\lambda^6)\) or less. With the score prescription of §4, (9) gives \(\Lambda=\lambda^6\) for (7) and the same gradient cost for a covariance input error. Apply (5) through N. The true terminal charges in §§1–2 therefore cost \(O_L(\lambda^6)\) in total. The cost of replacing both covariance inputs in the true law is \(O_L(\lambda^7/R+\lambda^{12}/R^2)\), by the standard deviation proof of §3 with the new input error \(O_L(\lambda^6/R)\) in conditional standard deviation, averaged in middle moments. In this argument one may first compare the retained input with the full one by subtraction, without using any Poincaré estimate for its bare fifth coefficient.

Here are details for the new scalar Gaussian terms. Those without a fifth-grade determinant vertex are covered by NV (1) and its §5. Retaining additional action vertices of grade at least five only removes some omissions addressed by the absolute estimate NV (10). The terms of weighted grade five from j with fewer than five ordinary slots also satisfy that estimate. Consider now a connected paired graph of grade n with l low marks, \(l=1,2\), p stored low inputs x and \(J\ge1\) exceptional fifth-order determinant vertices. It has at least two vertices and \(n\ge6\), since such a vertex first occurs in an inserted score or one side of a covariance.

Apply the NV §5 threshold count, retaining at a threshold the large edges in the G graph. Let C be the number of resulting components, e the number of small edges, u the number of grade-one vertices with no large incidence and \(J_0\) the number of exceptional vertices with no large incidence. The cumulative inverse exponent at that threshold is at most
\[
                       4(C-1)-2e-u+J_0 .
\]
This follows by using first norms on a largest-edges-first tree, maximum entries off the tree, the one-difference cubic factors, and the reciprocal of each exceptional vertex's **largest** incident scale from §4. For \(C=1\) every vertex has a large incidence, since the graph has at least two vertices. Thus \(J_0=0\) and the exponent is nonpositive. For \(C\ge2\),
\[
                   n\ge 2C-u+3J .
\]
Indeed the only exceptional cheap component would be a singleton ordinary grade-one vertex with a large self-loop. Its remaining edge would carry zero frequency. Any component with j exceptional vertices, \(j\ge1\), has grade at least \(5j\ge2+3j\). With \(e\ge C-1\) and \(J_0\le J\) the exponent is at most \(n-4\), and at most \(n-6\) if there is no bridge since then \(e\ge C\). A bridge requires at least two external link legs on each side by translation and H support, hence \(p\ge2\) if a bridge occurs. Angles supply zero momentum. The x factors pay \(O_L(R^p)\). The entire graph therefore costs at most
\[
                      O_L(\lambda^n R^{6-n}),\qquad 6\le n\le N.     \tag{10}
\]
In particular even the grade-six zero-leaf covariance has bounded unscaled cost. An indiscriminate \(1/R\) multiplier on the entire fifth tensor at all thresholds would lose this conclusion. The sum of (10) is \(O_L(\lambda^6)\).

Finally the direct charges are
\[
            \|E D_1\|_\infty+\|E D_2\|\lesssim_L\lambda^5 R.
\]
Use NT §4 with (4), and NR §4 with \(b_1\) there replaced by \(O_L(\lambda)\). More explicitly the three-high-field expectation on the Hessian side costs \(O_L(\lambda q^2)\) at largest scale q by one integration on the smallest field. The corresponding four-field difference from Gaussian in the gradient costs \(O_L(\lambda q^3)\), by the same integration and the two-field comparison, or \(O_L(\lambda q)\) if two of the bounded factors are dropped. The five-line denominator is at worst q in these estimates, and a stored x gives its own R gain after the argument of NR or NT. The pure Gaussian constant in the gradient is projected out. The angular Hessian term \(av\) uses \(E_Hv=O_L(\lambda R)\). These inequalities use (4) on specified entries after shell projections. In particular no bound on the random maximum of B is used. This proves the second line of (3).

### 6. The middle mean and the soft row

In NA §§6–7 put \(u=m-\mu,\ w=z+\mu,\ e=dR,\ \eta=e/r\). The four ratios \(r/\theta,\ e/r^2,\ e/\theta^2,\ \eta/\theta\) have exponents \(\tau,\tau,3\tau,2\tau\), respectively. The error after the leading cubic in the general Hessian relative to \(Q_a\) is \(O_L(\lambda^2 R^2)\ll e\), using \(\lambda\ll R\) for grade four and (3) for higher terms. The estimates NA (15)–(20) therefore apply, including the entrywise centered third moment \(O_L(\eta R^2)\). For NA (25) use the mixed bound (8) divided by \(\lambda\), which is \(o(e)\).

The last bracket error in the **first** inequality of NA (21) can be replaced by
\[
 O_L\big(\lambda dR^2+\lambda^3R^3+d^2R+
              \lambda^4\theta+\lambda^4R^3+\lambda^5 R+\lambda^6\big).
                                                                    \tag{11}
\]
The first three terms are from NA (11) and keeping \(Q_a\) exact. The fourth grade is as in NP §6 and NS §4. For a direct check, a single x costs \(O_L(\theta)\) after expectation and the triple expectation costs \(O_L(\theta R^2)\). Their fourth-grade kernels have rooted costs \(O_L(1)\) and \(O_L(R^{-2})\) by NP (13), or by integrating the fourth Hessian along the segment from zero. Terms with at least five x's give \(O_L(R^3)\) at that grade. Use (3) for the remaining terms.

In fact the resulting bound improves the mean to
\[
                              \|\mu\|_\infty\lesssim_L r .           \tag{12}
\]
To check this before division by \(r^2\), the leading \(dR\theta\) and \(\lambda R\theta^2\) both equal \(O(r^3)\) since \(3c=2\sigma+\zeta\). The terms \(\lambda^2R^2\theta,\lambda R e,\lambda^2\eta R^2,\lambda^2\theta^3\) have respective margins \(3\tau,3\tau,5\tau,2-3\tau\) relative to \(r^3\). The seven terms of (11) have margins
\[
       3\tau,\quad6\tau,\quad1,\quad2-2\sigma-3\tau,\quad
       1+6\tau,\quad2-2\sigma,\quad3-3c .
\]
All are positive. Translation gives the starting value zero at \(z=0\). Since \(r\ll\theta\), (12) closes the middle bootstrap by continuity.

For unit soft tests the fourth-order estimate relative to \(\mathcal P\) is the NL (1) version used in NO,
\[
              O_L\big(\lambda^2dR+\lambda^4(R^2+r+d)+d^3\big).
\]
Its individual margins relative to \(d^2\) are \(\zeta-\sigma,\ 2(\zeta-\sigma),\ 1+c-2\sigma,\ 2-\sigma,\ 2+\sigma\). The additional terms from (3) have margins \(1+\zeta-2\sigma,\ 2-2\sigma\). In NA §8 the mean third-grade terms \(\lambda^3 R\theta\) and \(\lambda^3R^{-1}((\theta+\eta)R^2+\theta^3)\) also have a strict saving since \(\theta\ll R,\ \eta\ll\theta,\ \lambda^3R\theta=\lambda^2dR\). Thus NA (22)–(27) apply with the changes just specified. The middle variance is subtracted and the mixed trace there must be included. The resulting one-loop cost \(\lambda^2r^2\) is \(o(d^2)\). The two terms \(O((\epsilon+\epsilon^2)d_h^2)\) on a unit test of derivative norm \(d_h\) have the same log-free constants as in NA §8. Taking \(\epsilon\) small gives \(\Phi''\asymp D|_S\). The high, middle and soft probabilities outside half their respective caps are superpolynomially small as in NA, by \(R/\lambda\), \(L^{12}\) and \(\theta/r\), respectively. This proves the conditional local claims.

### 7. Adaptive coverage and thermal count

Use the original-law arguments of NU §4, conditional on its antecedents including MD and NI. Write \(\Delta=3/2-\alpha>0\). Replace its fixed reference exponent throughout by
\[
                a_0=1-\Delta/4,\quad D_0=\lfloor t^{a_0}\rfloor,
                  \qquad n=\lceil128 b/D_0\rceil .
\]
Thus \(7/8\le a_0<1\). Use the MD supplied reference cutoff \(t^{-\gamma}\) with \(a_0-1/2<\gamma<a_0/2\), also fixing the other MD constants at this reference exponent. In the NK §2 calculation the MFT bound on the co-closed potential at the reference, the ML angular commutator bound and NE (3) apply in that order. Use the actual MD pressure at the reference before choosing the failure exponents for MA appendix (A6). Increasing these fixed powers pays for its polynomial factor and all patch and rectangle tests, since \(b/D_0\) grows by a power. The pressure premise NI (6) at periods at least \(2D_0\) is covered by MD (1). These uses require both coverage and pressure from the smaller reference.

The two strict powers for NI §§6–7 are
\[
        n^2/D_0=O(t^{-5\Delta/4}),\qquad
                   n\lambda=O(t^{-3\Delta/4}).
\]
Thus its rectangle loss parameter can be one, for arbitrary integer periods in the target cube. This is unrelated to the Fourier parameter r. In the actual Wilson law the patching conclusion with probability at least \(1-t^{-60}\) gives a chart among sixteen wrapping signs satisfying the required angular margins and \(v=d_1^*T+w,\ \|T\|_\infty\le C\lambda L,\ \|w\|_\infty\lesssim_L\lambda/D_0\), as in NU §4. The deterministic low restriction below \(q=r,R\) therefore costs \(C\lambda L^5 q+O_L(\lambda/D_0)\). The soft and middle caps have strict interior margins since
\[
 b\lambda r=O(\lambda^{c-\sigma}),\quad b\lambda/D_0=O(n\lambda),
 \quad (D_0R)^{-1}\ll1,\quad 5<12 .
\]
The full maximum is \(o(R)\). The high cap follows from it and the previous restriction below R.

The inverse and injectivity threshold in NK §3 is \(\epsilon+\lambda R L^{12}/r+c_*\), still small. The general Hessian after grade three used with (8) gives the joint inequalities NK (6) at both splits as in NU §2. The mixture with the sixteen images only enters after establishing the unselected law bounds. Thus NF as in NK §4 applies with unchanged energy coefficient up to a fixed factor. The oscillation under angular bins costs \(O(t^{-9+5\alpha})\), and the fallback and selector use \(b^6 t^{-60}=o(1)\). In the even renewal of NK §5, \(s_b=2\lceil3b/4\rceil\), the last term costs \(O(t^{-7+4\alpha})=o(1)\). The dimension sum with weights \((3/4)^{7j/8}\) stays bounded. This gives the initial log trace bound \(O_\alpha(L)\) for triples in \([b,2b]^3\).

For the fully projected transfer \(U_B=T_B/\|T_B\|\) at spatial periods B with product \(V_B\), put \(z_B(h)=\log{\rm Tr}\,U_B^h\). Using the separate convex extension R398 §2 as in NK §5 gives
\[
 \begin{aligned}
 0\le z_B(h)\le2z_B(h)-z_B(2h)&\le C_\alpha L V_B/b^3
                                            &&(h,B_i\ge s_b),\\
 0\le g(N')/|N'|-p_\infty(t)&\le C_\alpha L/b^4
                                            &&(N'_i\ge s_b).
 \end{aligned}                                                       \tag{13}
\]
Here \(g(N')\) is the original log integral, \(|N'|\) the four-volume, and \(p_\infty\) the limiting log integral per site. Sides in (13) are arbitrary integers in the indicated range. The rank and rational bit-work bounds of NU §5 then hold with this \(\alpha\), using its algorithmic width \(\lceil t^7\rceil\), since \(4\alpha<6\). For spatial side \(2m\), \(h=m,\ \log m\asymp t\), the density bound is \(O_\epsilon((\log m)^{-9/2+\epsilon})\) at any fixed \(\epsilon>0\), by first choosing a fixed exponent below \(3/2\). This is still a volume-dependent upper bound on the log trace and gives no small absolute thermal threshold or continuum mass gap.

### 8. Why the endpoint is different

At \(\sigma=1\) the proof would need
\[
                  \lambda\ll R,\qquad \lambda R\ll r,\qquad
                         r\ll\theta\asymp\lambda^2 .
\]
These cannot coexist. The incompatibility already concerns the deterministic complement and the conditional cutoff tails. In the middle estimates the angular charge \(e=dR\) requires both \(e\ll r^2\) and \(e\ll\theta^2\), the latter equivalent to \(R\ll\lambda\). At these powers the \(\lambda^4R^2,\lambda^2dR,\lambda^5R,\lambda^6\) soft costs would all need improvement even at \(R\asymp\lambda\). In particular (10) at grade six and the NV grade-six constant alone give only \(O_L(\lambda^6)\), whereas \(d^2\asymp\lambda^6\). The coefficient of the zero-leaf mass would have to be controlled with its full sign including higher Jacobian contributions. Also (2) uses a fixed positive \(1-\zeta\). The proof gives no uniform limit by increasing N with t. Independently the NI comparison using MD below the first power has \(n\lambda\) growing for \(\alpha=3/2\).

Here is a precise cancellation at the level of one extra **formal** integration. Put
\[
  R=\lambda^{1-\delta},\qquad Q=\lambda^{1+3\delta},\qquad
  r=\lambda^{2+\delta},\qquad 0<\delta<1/5 .
\]
Now \(\lambda\ll R,\ \lambda R\ll Q,\ \lambda Q\ll r,\ r\ll\theta\). Moreover \(dQ\ll r^2\), and \(\lambda^2 dQ\ll d^2\). One could put an upper middle band \(I=[Q,R)\) above the final middle band. At the deterministic level use a separate cutoff \(\lambda Q L^{12}\) on the latter band, so the complement smallness involves \(\lambda R L^{12}/Q\) and \(\lambda Q L^{12}/r\). This change alone gives no curvature estimate.

For a cutoff space A equal to H or \(H\oplus I\), set in **unscaled** coordinates
\[
  \mathcal L_A(u,a)=\tfrac12\log\det(P_A S_a''(u)|_A)-j_a(u).
\]
Work near the origin at fixed box, on two external marks supported below Q. The first coefficient of the fluctuation determinant of sequential stationary elimination of H followed by I is exactly the corresponding coefficient for \(H\oplus I\). Indeed the stationary displacement of H over the other inputs has derivative given by the inverse high Hessian times the negative cross block. The stationary Hessian in I is the Schur complement in the joint Hessian, evaluated at the common stationary point. Hence its determinant times the H determinant is the joint determinant. The log Jacobian is evaluated once at this point. For the one-loop coefficient the first shift in that point from the one-loop correction multiplies the zero stationary action gradient. At every constant a near zero, at zero external field the stationary point and its first external derivative are zero by translation. A second derivative of the stationary displacement multiplies the first derivative of a translation-invariant scalar on a nonzero frequency space, also zero. This holds before differentiating once in a.

Consequently, on these marks, the net one-loop term linear in the angle and quadratic in the external field is exactly
\[
        \lambda^2\partial_a \mathcal L_{H\oplus I}''(0,0)[a],
          \qquad \|\lambda^2\partial_a\mathcal L_{H\oplus I}''(0,0)[a]\|
                                  \lesssim_L\lambda^2dQ .
\]
The last estimate uses NA §4 with cutoff Q. The cancellation requires differentiating the inverse and the mixed H–I contractions, as well as the explicit vertices. This replaces the formal angular \(\lambda^2dR\) price, without claiming the variance error \(O_L(dR)\) of NA (22) has improved in the true law. To use the new split one needs a genuine \(I\)-integration with signed errors, recombining the terms linear in the lower background as well as those linear in a. Applying (6) naively at scale Q would make \(\lambda/Q>1\). A replacement must exploit the upper frequency R of that band or a stronger cancellation. **GAP.** This restriction of the proof gives no lower bound on the true count. The retained spectrum, the physical threshold and the continuum gap remain open.
