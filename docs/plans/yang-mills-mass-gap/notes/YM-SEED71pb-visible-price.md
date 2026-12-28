# YM-SEED71pb. Conditional likelihoods on the original visible data

## Result

We can evaluate the two-sided log comparison of the two SEED71p references at **true Wilson readings**, simultaneously over subsets of the exposed layers. A subset may partially read k layers, with no restriction on which other layers it reads in full. The same result covers terminal readings, and every prefix and stopping time of a reveal that takes one layer at a time.

Use the hypotheses and symbols \(H,\beta,s,n,R,Y,L\) of SEED71p (1). For \(0\le k\le s\) put
\[
 a_k=n^{-1/2}+n^{3/4}\beta^{-1/14}\log^2(2\beta)
       +n^{43/4}\beta^{-1/2}+(k+1)n^{11/4}\beta^{3/2}/s .
\]
Write \(\mathcal I_k\) for the sets of visible edge indices with at most k partially read layers. The actual observation for a deterministic I is
\(\mathcal G_I=\sigma(\mathcal H_0,\bar V_I)\), where \(\mathcal H_0=\sigma(O,B)\) and \(\bar V_r=\xi_r V_r\) uses independent fair signs on the s longitudinal layers. Let \(\mathbb P,\mathbb Q_g\) denote the original and reference laws after this operation, with the original history distribution in both. Set
\(w_{g,I}=d\mathbb Q_g|_{\mathcal G_I}/d\mathbb P|_{\mathcal G_I}\).
For sufficiently large \(\beta\),
\[
 \boxed{\displaystyle
  E_{\mathbb P}\max_{I\in\mathcal I_k}
               \left|\log\frac{w_{f,I}}{w_{f_R,I}}\right|
                                  \le C_H s^3 a_k .}                \tag{1}
\]
There is no factor counting subsets. The proof first bounds the omitted first moment after pinning, using the actual templates. It allows worst representatives of the partially observed layers. The two signed comparison consequences in §4 use different weights.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71d, m, n, oa, ob and p. The PI checked the complete-layer symmetry, the common outer law, the cost of stopping near partially read layers and the subprobability comparison. An author-side reader checked the maximum over supplied pins. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71d-blanket SEED71m-collar SEED71n-compensation SEED71oa-low-modes SEED71ob-holonomy SEED71p-averaged-frames
do
    git show 3413bfdb4:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. The conditional correction and the raw representatives

In this note write \(Q_R\) for the full truncated field law (including independent signs if needed), with the same outer history distribution as the original, and \(Q_f\) for its full multiplier counterpart. Define
\[
 J_I=-\log E_{Q_R}[e^{-Y}\mid\mathcal G_I]\ge0,\qquad
       \log(w_{f,I}/w_{f_R,I})=L-J_I .                              \tag{2}
\]
This follows by projecting the **normalized** ratio \(e^{L-Y}\). The empty mask has \(J_\emptyset=L\). All projected laws are equivalent at finite parameters, by positivity of the action densities and the common chart and sign channels.

At fixed observed data the conditional law of Y under \(Q_R\) is a mixture over raw representatives for the supplied pins. For each such representative take the raw law given just \(\mathcal H_0\) and those raw pins. This uses independence of the auxiliary signs from the field. The mixing weights are posterior weights under the reference. We will not need their values.

On a fully read layer r one may change the representative freely for Y. Apply the hidden flip \(T_r\) of SEED71d while negating all the visible links of r. The chart and O are fixed. The remaining mixed plaquettes and the bottom functional are preserved, including Y, by SEED71m §3 and SEED71n §2. Each changed pure outer factor has just one visible edge at r with all other links in O. Its quotient is constant at these pins, even if some other layers are incomplete. The Haar change of variables also preserves the base disintegration at the chart. Thus the normalization cancels the constant and the law of Y is unchanged. The conditional identities hold off a common null set since at each volume all index sets and sign lists are finite and their readings are equivalent to the corresponding Haar disintegrations. In particular for the terminal mask the law of Y is exactly the one at the original raw V.

Evaluate the projected kernels on one entire original field \(\omega\). For each I keep the actual values \(V_I(\omega)\), allowing a sign choice per partially read layer only. Write \(K_{I,\zeta}(\omega)\) for the truncated raw field kernel at \(\mathcal H_0(\omega)\) and these raw pins. By Jensen and the preceding symmetry,
\[
 0\le J_I\le \max_\zeta K_{I,\zeta}(\omega)Y .                       \tag{3}
\]
The bound holds for all auxiliary signs. Choose a measurable maximizing pair \((I,\zeta)\) in the finite set for the right side, also maximizing over I. Define \(E_*\) by sampling the original \(\omega\) first and then drawing an auxiliary field from the selected kernel at its supplied pins. **The kernel does not condition on the selection event.** This is a device to integrate the maximum of a family of functions on the original field. In particular the template marginal stays exactly the original one.

### 2. Column estimates for this joint draw

Use the cube \(C=[0,s-1]^3\) of bottom vertices, top time \(2s\), depth H and the vertical frames of SEED71oa. Write U for the trial bottom connection, \(R_e\) for the outward three-edge template, and
\[
 A_2=s^{-3}\sum_e E_*\beta|U_e-R_e|^2,\qquad
 A_4'=s^{-3}\sum_e E_*\beta|U_e-R_e|^4,\qquad
 d=(k+1)\beta/s .
\]
We claim
\[
             A_2\le C_H(1+d),\qquad
             A_4'\le C_H(n^{10}/\beta+n^2d).                      \tag{4}
\]

For each fixed original sample and selection, condition further within its kernel on the verticals and the lateral links outside the column comparison. At depths 1 through H all internal spatial links are free, away from the chart. At depth zero all internal top links except unobserved j links are pinned. Use the column costs
\[
 C_e=|U_{e,0}-R_e|^2+\sum_{l=1}^H|U_{e,l}-U_{e,l-1}|^2,\qquad
 P_e={\bf1}_{\rm pinned}|U_{e,0}-R_e|^2
\]
and the template price \(K_e\) given by the sum of incident squared template face chords. Retain pinned tether constants on both sides of the comparison. With \(P_e^0\) the squared chord from the original top link to its template, we have
\[
 P_e\le P_e^0+4\,{\bf1}_{\{e\ {\rm points\ along}\ j,\
                         x_j(e)\ {\rm partially\ read}\}} .         \tag{5}
\]
There are at most \(k s^2\) such internal edges. The variables \(\beta P_e^0,\beta K_e\) have uniformly bounded second moments under the outer draw by the ordinary plaquette bounds, regardless of selection.

For the first estimate use the whole-cube comparison of SEED71oa §4. In the numerator of the conditional moment of \(\exp((\beta/4)\sum C_e)\) keep half the chain prices, dropping touched nonnegative spatial and correction terms. Each free link contributes at most \(C\beta^{-3/2}\) on successive integrations upward, including in a column with pinned top. In the denominator take independent caps of chord radius \(\beta^{-1/2}\) about the templates on the free links. Each contributes at least \(c\beta^{-3/2}\) in Haar mass. Thus both Haar powers use the **same new count** of free links. Jensen on the caps charges at most
\[
 C_H\Big(s^3+\beta s^2+\beta\sum_e(P_e+K_e)\Big)
                   +E_{\rm caps}\beta\mathcal B_{f_R}
\]
in the log bound. The bottom cap law depends only on the original templates in the vertical frames. Its last term costs \(O(s^3)\) in outer mean by SEED71oa (6), since no bottom edge was pinned and the templates keep their original joint law. Use (5) and \(|U_e-R_e|^2\le(H+1) C_e\) to obtain the first estimate in (4).

For the second estimate regard the box sides and every partially read j level as additional stopping surfaces. For each seed column e let t be its distance to the closest such surface in lattice coordinates, using anchor distances. For every realization the number of seed columns at any given t is at most \(C(k+1)s^2\). In a central ball of columns with enlargement \(b\le C n\) avoiding all these surfaces, the comparison of SEED71oa §5 and SEED71nb §2 is unchanged. The pinned tethers there are bounded by \(P^0\). More explicitly, with \(X_r=\beta\sum_{y\in A_r}C_y\) on the column graph ball \(A_r\), put
\(J_r^0=\sum_{y\in A_r}(1+\beta P_y^0+\beta K_y)\).
For a coefficient \(1\le D\le C_H\sqrt n\), \(\theta=D/(1+D)\), one has
\[
 X_r\le\theta X_{r+b}+\theta J_{r+b}^0+(1-\theta)Z_r .             \tag{6}
\]
The positive excess \(Z_r=(X_r-D[J_{r+b}^0+X_{r+b}-X_r])_+\) has upper tail at most \(e^{-u/4}\) at u given the original sample and the selected kernel's links outside the moved columns. Indeed the enlarged ball covers every touched correction square, with total coefficient bounded by \(C\sqrt n\). The cap comparison drops those squares in the numerator and pays their walk majorants in the denominator. The annular price \(X_{r+b}-X_r\) is fixed there. This gives the same exponential moment bound as in SEED71oa (7), with the larger \(J^0\).

Iterate (6) from zero for \(\lfloor ct/b\rfloor\) steps with c small enough for every enlarged ball and its incidences to fit. The number of steps can depend on \(\omega\). For each deterministic step index i, extend its overshoot by zero when unused. Its joint second norm remains bounded by the conditional tail, and the price \(J^0_{(i+1)b}\) on the active event has second norm at most \(C_H(1+(i+1)b)^3\) by dropping that indicator and using the original field. For radii too large to fit anywhere take zero. Thus the sum of all nonterminal contributions has second norm at most
\[
              C_H b^3\sum_{i\ge0}\theta^i(i+1)^3\le C_H n^5 .
\]
No conditional ordinary face estimate given the maximizing choice is required. The terminal contribution is bounded pointwise by \(C_H\beta(1+t)^3 e^{-c_H t/n^{3/2}}\) using compactness. Divide by \(\beta\) and square for the fourth chord. Cap the squared terminal bound by a constant using the deterministic chord bound, keeping the squared nonterminal contribution separately. The sum over t of the capped coefficients is \(O_H(n^2)\), by splitting at \(C_H n^{3/2}\log(2n)\) as in SEED71oa §5. Apply the count per t **pointwise** before outer expectation. Multiplication by \(\beta/s^3\) proves the second assertion of (4).

### 3. Joint spectral price and simultaneous logs

The intermediate band of SEED71p §4 uses the raw conditional draw only through the unchanged template law and the bound on \(A_2\). If \(d>1\) the price of every U path comparison of length \(O(a)\) there has the extra factor at most \((1+d)^{31/64}\), by (4) before interpolation. All squared bounds on the transported means therefore allow a factor \(1+d\). The projected column curl costs \(C u A_2\) as before. Thus for the joint expected scaled curvature mass per site at \(D_U\le u\) we may use
\[
 C_H\left[(1+d)(u\log^4(2\beta)+\beta^{-4/7}\log^2(2\beta))
                        +n^{10}/\beta+n^2 d\right].
\]
At the upper frequencies SEED71oa (3) and (4) of this note give
\(C_H[(1+d)(u+\beta^{-1/3})+n^{10}/\beta+n^2d]\).
At the very bottom SEED71ob conditions on arbitrary nonbottom links. Its local curvature argument still applies since no observation constrains any bottom link in the cube and the selected kernel at each sample imposes only its specified raw pins.

Integrate as in SEED71p §5, with the same breakpoints \(c/(\beta n^{3/2})\) and \(\beta^{-1/3}\). We obtain
\[
 \frac{E_*Y}{s^3}\le C_H\left[
 (1+d)(n^{-1/2}+n^{3/4}\beta^{-1/14}\log^2(2\beta))
    +\sqrt\beta\,n^{3/4}(n^{10}/\beta+n^2 d)\right]\le C_H a_k .    \tag{7}
\]
The terms with the extra factor d in the first group are absorbed by \(\sqrt\beta n^{11/4}d\). By (3) this bounds \(E_{\mathbb P}\max_I J_I/s^3\). Since \(L=J_\emptyset\), (2) proves (1).

An adaptive rule that uses only the current readings and independent common randomization, and reveals one layer completely before starting another, stays in \(\mathcal I_1\). At a fixed step or a stopping time the likelihood of the transcript is the corresponding projected likelihood. Indeed after fixing the common coins each path event is measurable in its revealed coordinates, and the same decision indicators multiply both laws. Thus (1) also bounds the expected maximum along such a rule, including its decision to stop. An arbitrary selection after seeing unrevealed data was used only in proving (7).

### 4. Two consequences for the original sign

Use the terminal mask, so \(k=0\) suffices. Write \(w_g=w_{g,I}\), \(J=J_I\), and keep the same sign mean m of SEED71n (7) in every integral. Its absolute value is independent of the auxiliary representative. The reference laws enter only through their densities.

**Second moment with a deleted event.** For \(a>0\) let \(E_a=\{|L-J|\le a\}\). Then
\[
 \mathbb P(E_a^c)\le C_Hs^3 a_0/a,\qquad
 e^{-a}\int_{E_a}\frac{m^2}{w_{f_R}}\,d\mathbb P
 \le\int_{E_a}\frac{m^2}{w_f}\,d\mathbb P
 \le e^a\int_{E_a}\frac{m^2}{w_{f_R}}\,d\mathbb P .                 \tag{8}
\]
Here \(a_0\) is the rate at \(k=0\) defined above. A test for \(\int|m|\,d\mathbb P\) can drop \(E_a^c\) at the stated absolute probability cost. The full second moment on that discarded set has no such bound.

**Additive comparison for a subprobability.** For any common \(0\le z\le1\), in particular \(z=|m|\) or \(m^2\), put
\[
 \nu=z\mathbb P,\quad t=\int z\,d\mathbb P,\qquad
 D_g(z)=\int z\log(z/w_g)\,d\mathbb P .
\]
Use zero at \(z=0\). This functional may be negative. Direct subtraction and (1) give
\[
 |D_f(z)-D_{f_R}(z)|\le C_H s^3 a_0 .                              \tag{9}
\]
For any event E of the common visible history with \(0<\mathbb Q_g(E)<1\),
\[
 D_g(z)\ge (t-\mathbb P(E^c))\log(1/\mathbb Q_g(E))-\log 2-1/e .
                                                                    \tag{10}
\]
Indeed for \(t>0\) apply binary relative entropy to \(\nu/t\), multiply by t, and add \(t\log t\). Use \(\nu(E)\ge t-\mathbb P(E^c)\). The claim for zero t follows directly. Also, with \(r=d\nu/d\mathbb Q_g\), the negative part of \(r\log r\) integrates to at most \(1/e\). Hence \(\nu(r>e^a)\le (D_g(z)+1/e)/a\). These comparisons involve the actual weight z throughout.

Jensen under \(\nu/t\), for \(t>0\), gives
\(D_g(z)\le t\log(\int r^2\,d\mathbb Q_g/t)\).
For \(z=|m|\) this second moment is the outer average of SEED71n (7). The reverse estimate can fail badly. In a two-atom control due to the PI let \(\mathbb P(A)=e^{-V},\ \mathbb Q(A)=e^{-3V},\ z=1_A,\ V>0\). Then \(D=2Ve^{-V}\) while the second moment equals \(e^V\). This checks the distinction for general dominated weights.

For example, on a common sequence of parameters and approximations, suppose \(\mathbb P(E^c)=o(1)\) and \(\log(1/\mathbb Q_g(E))\ge b\to\infty\) for one of the two laws. If \(s^3 a_0=o(b)\) and \(D_{g'}(z)=o(b)\) for the other, then (9)–(10) give \(t=o(1)\). For \(z=m^2\) use \(E_{\mathbb P}|m|\le\sqrt t\). This implication requires a signed input and compatible rates. With z identically one, (9) instead compares the two ordinary relative entropies of the original visible data against the references.

Use \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and take the original cutoff first at each issued index, then the prescribed outer returns. For the issued coupling on the test torus, SEED71p §6 gives \(a_k=O_{H,k}(\beta^{-1/45})\) for fixed k at \(n=\lfloor\beta^{2/45}\rfloor\). Thus (1) is subvolume in original mean and probability, including for \(k=1\).

## Not done / not checked

**GAP:** The absolute value in (1) concerns a log likelihood ratio under the original data. The bound does not estimate a full reciprocal moment or force the signed entropy in (10) to be small. SEED71nb supplies separation at fixed order, while the vanishing per-site comparison uses growing order. Those two assertions alone leave the rate comparison unproved. A separate possibility is to place the forecast test outside the corrected cube. No sign decay, physical seed or mass gap follows.

## Resume here

Seek a signed estimate that subtracts the common even log likelihood before taking absolute values. Equation (9) permits the same bounded sign weight under either reference if the error is affordable at the intended scale.
