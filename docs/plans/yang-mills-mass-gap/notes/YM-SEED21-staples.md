# YM-SEED21. Signed staple contrasts under the Wilson reveal law

## Result

For two raw links without a common face we obtain the SEED20b exchange odds in two ways. One integrates a signed covariance along two quaternion chords. The other conditions the original pair of replicas on their unordered endpoint pairs. Integrating the signed assignments over disjoint neighborhoods gives monotone upper bounds with an explicit first subtraction. The force weight and both reveal prefixes stay fixed.

There is a quantitative obstruction at physical width. In the unordered-pair formula, replacing the product of the two local assignment means by its absolute value **before taking its conditional expectation** gives a root mean square contrast bounded below by a positive numerical constant for every nonzero incoming entry, uniformly for \(\beta\ge1,\ w\ge2,\ d\ge4\). This persists with the actual squared force weight. The corresponding matrix norm grows at least as the square root of the number of raw output links if the incoming cost is nonzero. For the absolute two-hidden-copy product in the chord formula the lower bound is of order at least \(1/(1+6\beta)\). These are limitations of the unsigned upper estimates. Neither gives a lower bound on the signed Wilson response.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED19–20b. Three same-family collaborators helped check the local spin estimates, conditional sign construction and normalized Wilson example. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED19-field SEED19b-interior SEED20-jump SEED20b-swaps
do
    git show c0ff4d21d:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Two signed formulas with the same outer pair

Use precisely SEED20b §§1–3, with raw lists for both J and \(S_*\). Inward from R the two full skins are J at distance w and \(S_*\) a further d layers inward. Keep
\[
 \mathcal E=(\mathcal D,R),\qquad
 \mathcal D=(t,B_Y,C,\sqrt t\,U+G),\qquad
 [f]=\tfrac12\int_0^T E[\sigma^2 f]\,dt ,
\]
with the original noise, history law and variance of SEED19 §1. The prediction on J is
\[
 H=E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J]
\]
with the same earlier Poisson field \(v_0\). For a crossing \(u=u_j,z=z_e\), condition on \(\mathcal C=(\mathcal E,u_{<j},z_{<e})\). Set
\[
 A(u)=E[H\mid\mathcal C,u]-E[H\mid\mathcal C],\quad
 a_{je}=[|A(u)|^2],\quad \delta A=A(u)-A(u').
\]
Here A denotes the prediction increment. At a compressed terminal use a full X sweep followed by projection onto the original \(B_X,A(X)\), subtracting \([|M_*-M|^2]\) as in SEED20b (1). The staple formulas apply to links and do not treat a label as a link.

Draw \((u,z),(u',z')\) from two independent copies of the true conditional pair density p given \(\mathcal C\), against normalized Haar. With \(L=p(u,z)p(u',z'),\ L^\times=p(u,z')p(u',z)\), use
\[
 \Omega=\log(L/L^\times),\qquad
 \theta=\frac{L-L^\times}{L+L^\times}=\tanh(\Omega/2),\qquad
 r_{je}^2=\frac{[|\delta A|^2\theta^2]}{2a_{je}}.                   \tag{1}
\]
Use zero at \(a_{je}=0\). This is the sufficient exchange ratio of SEED20b (10). The exact directional prediction ratio of its (3) can be smaller. Keep the outer law in (1) for every formula below.

**Chord integral.** With no common plaquette, write the hidden links as x. All terms involving u or z in the exponent are
\(\beta(u\cdot S_u(x)+z\cdot S_z(x))\)
in real quaternion coordinates. Each staple sum has six unit contributions. Orientation and conjugation are included in these vectors. Let \(d\lambda(x)\) be the remaining reference times all other weights. Given R, Y-side information does not affect this inward specification. All other free interior links, including the later list entries, are integrated. Define
\[
 \begin{split}
 u_b&=u'+b(u-u'),\qquad z_c=z'+c(z-z'),\\
 Z_{bc}&=\int e^{\beta(u_b\cdot S_u+z_c\cdot S_z)}\,d\lambda,\qquad
 d\pi_{bc}= Z_{bc}^{-1}e^{\beta(u_b\cdot S_u+z_c\cdot S_z)}\,d\lambda .
 \end{split}
\]
These are positive auxiliary laws for \(0\le b,c\le1\). At the interior of the chords use quaternion conjugation on reversed occurrences. They need not correspond to group-valued endpoint conditions. Put \(\delta u=u-u'\) and \(\delta z=z-z'\). Then
\[
 \begin{split}
 \Omega
 &=\log Z_{11}+\log Z_{00}-\log Z_{10}-\log Z_{01}\\
 &=\beta^2\int_0^1\!\!\int_0^1
          \operatorname{Cov}_{\pi_{bc}}(\delta u\cdot S_u,\delta z\cdot S_z)
                                                           \,db\,dc\\
 &=\frac{\beta^2}{2}\int_0^1\!\!\int_0^1
       E_{\pi_{bc}^{\otimes2}}[(\delta u\cdot\Delta S_u)
                               (\delta z\cdot\Delta S_z)]\,db\,dc . \tag{2}
 \end{split}
\]
Here \(\Delta S\) subtracts the two hidden-copy values, with the same order in both factors. Differentiation under the integral is valid by compactness and bounded staples. There is no direct mixed derivative of the exponent because of the face exclusion. The pair normalization cancels only in the first line. Each of the two copies in the last line uses its own factor \(Z_{bc}^{-1}\).

**Unordered endpoints.** Alternatively draw two complete independent copies under the common prefix. Record \(\mathcal U\), the two *separately* unordered pairs of u values and z values. Order each pair by a measurable convention and use these orders for the signs of \(\delta u,\delta z\) in the following display. Let \(\epsilon,\eta\in\{-1,1\}\) indicate which member of each pair went to copy one, with plus for the first member. Ties have measure zero. Given \(\mathcal C,\mathcal U\),
\[
 \begin{split}
 \theta_{\rm ord}&=E[\epsilon\eta\mid\mathcal C,\mathcal U]
                 =E[\alpha\zeta\mid\mathcal C,\mathcal U],\\
 \alpha&=\tanh\big(\tfrac\beta2\delta u\cdot\Delta S_u\big),
 \qquad
 \zeta=\tanh\big(\tfrac\beta2\delta z\cdot\Delta S_z\big).            \tag{3}
 \end{split}
\]
Indeed the two equal-sign assignments have weight L each in canonical order and the other two have weight \(L^\times\) each. Given also both labeled hidden configurations, the assignments are independent with log odds \(\beta\delta u\cdot\Delta S_u\) and \(\beta\delta z\cdot\Delta S_z\), respectively. This proves (3). Returning both differences to their sampled orders restores the sign of \(\theta\) in (1). The square and \(|\delta A|^2\) are unchanged by either reorder. In particular no alternative product of one-entry marginals is used. The hidden draws in (3) have the posterior given the unordered pairs. They are different from the two chord draws in (2).

### 2. Signed averaging before the square

Let \(D_u,D_z\) be deterministic sets of unrecorded links strictly inward of R, including their respective entries, disjoint, with no face meeting both sets. They may depend on the mask and list positions. In both replicas keep all links outside them, as well as \(\mathcal C,\mathcal U\), generating a sigma-field \(\mathcal F_D\). Given this exterior the two groups of variables, including their assignment signs, are independent by face factorization. The fixed Y-side data are across R. Define
\[
 \alpha_D=E[\epsilon\mid\mathcal F_D]=E[\alpha\mid\mathcal F_D],
 \quad
 \zeta_D=E[\eta\mid\mathcal F_D]=E[\zeta\mid\mathcal F_D],
 \quad
 r_{je}(D)^2=\frac{[|\delta A|^2\alpha_D^2\zeta_D^2]}{2a_{je}} .
\]
Consequently
\[
 \theta_{\rm ord}=E[\alpha_D\zeta_D\mid\mathcal C,\mathcal U],
 \qquad r_{je}^2\le r_{je}(D)^2,\qquad
 r_{je}(D')^2\le r_{je}(D)^2\quad(D'\supseteq D).                    \tag{4}
\]
The inclusion is componentwise with both choices separated. The product is itself \(E[\epsilon\eta\mid\mathcal F_D]\), so conditional Jensen applies with precisely the same weight. The nonnegative difference for nested choices is the weighted squared difference of the two conditional products. These projections can remove conditional variations only down to the floor in (1). Even this floor is a sufficient comparison for the actual matrix of directional predictions. For \(w,d\ge2\) a fresh tree entry of SEED20b §4 already has zero response when its free incident star is included, provided the two neighborhoods remain separated. At the fresh vertex a rotation can change the endpoint assignment independently in each copy, preserving the exterior and the Haar integral.

For a first finite subtraction start with singleton sets. Add one hidden partner x of u, on just one of its faces, with the enlarged sets still separated. Given \(\mathcal F_D\) for the enlarged sets and both signs, the two x copies are independent spherical tilts of norm at most \(6\beta\). In each copy its contribution to \(S_u\) is an orthogonal image of its quaternion. The proof of SEED19b (4) before using the marked staple gives a covariance lower bound \(c_\beta I\) in every direction, where
\[
       c_\beta=\frac{3}{(4+6\beta)(3+12\beta)} .
\]
Thus \(y=\tfrac\beta2\delta u\cdot\Delta S_u\) has conditional variance at least \(c_\beta\beta^2|\delta u|^2/2\), also after removing the signs by total variance. Since \(|y|\le6\beta|\delta u|\), the two-copy variance identity for \(\tanh y\) yields
\[
        E[\alpha^2\mid\mathcal F_D]-\alpha_D^2
        \ge \frac{c_\beta\beta^2|\delta u|^2}{2}
                      \operatorname{sech}^4(6\beta|\delta u|).       \tag{5}
\]
With z still a singleton, multiply by \(\zeta^2|\delta A|^2/(2a_{je})\) and integrate to get the subtraction in the matrix entry squared. Nothing in (5) guarantees a useful size after many steps.

### 3. A physical-width obstruction to discarding the assignment signs

Assume \(w\ge2,\ d\ge4\), both lists full and raw, and \(\beta\ge1\). Define the unsigned replacement
\[
     t_{\rm abs}=E[|\alpha\zeta|\mid\mathcal C,\mathcal U],
        \qquad
     r_{\rm abs}^2=\frac{[|\delta A|^2 t_{\rm abs}^2]}{2a_{je}} .
\]
For every entry with \(a_{je}>0\),
\[
             r_{\rm abs}\ge
        c_*:=\frac78\left(\frac{31}{64}\right)^2
                           \tanh^2(\varepsilon^2/14)>0,
              \qquad\varepsilon=1/4096 .                           \tag{6}
\]
The small constant is only a uniform floor. The same lower bound applies to the root mean square obtained by squaring the product before taking its expectation. Neither substitution preserves signed cancellation.

**Two private links.** At u choose a partner x anchored off J. To see that one exists, translate the J cube to coordinates \(0,\ldots,L-1\). If some boundary coordinate transverse to u is zero or \(L-1\), take the opposite parallel link in a square going outward in that coordinate. Otherwise only the coordinate along u is at a boundary. Take a transverse link based at the head of u, one step inside or outside. This works with the positive-link anchor convention on both signs of the facet. At z choose a partner y off \(S_*\) the same way. Neither is on R or either list, by the separations. The links x and y share no square since their anchors are at least \(d-2\) apart in max distance. Neither meets the other marked endpoint in a square. The cube and the unit enlargements fit on the torus. Each partner occurs in exactly one face incident to its own endpoint. Thus, after other values are fixed,
\[
                 S_u=s_u+O_u x,\qquad S_z=s_z+O_z y
\]
with orthogonal matrices. The offsets and matrices do not use x or y. This remains true in both chord laws. For ordinary pins each partner conditional field has norm at most \(6\beta\), also for chord pins by norm submultiplicativity. In the ordinary law x and y are conditionally independent given the other links.

**Transverse concentration estimate.** Put \(B=1+6\beta\). A spherical tilt with parameter \(\kappa\le6\beta\) in a unit axis has density \(e^{\kappa t}/Z(\kappa)\) against probability Haar. At zero tilt the axis can be chosen arbitrarily. For any unit direction perpendicular to the axis the scalar marginal has density bounded by \(64\sqrt B\). In fact integrating over the remaining two-sphere gives density at r
\[
       \frac{2}{\pi Z(\kappa)}
                   \frac{\sinh(\kappa\sqrt{1-r^2})}{\kappa}
                   \quad(|r|<1).
\]
For \(\kappa\ge1\) the cap of angle \((1+\kappa)^{-1/2}\) gives
\(Z(\kappa)\ge e^\kappa/(32(1+\kappa)^{3/2})\).
Indeed the Haar cap mass is at least its radius cubed divided by 16 by integrating \((2/\pi)\sin^2 t\), and the loss in the exponent is at most \(1/2\). For \(\kappa<1\) use the direct Haar comparison. In particular an interval of radius \(\varepsilon/\sqrt B\) has probability at most \(1/32\).

**Paying the force weight.** Return to the sampled labeling of two independent complete replicas given \(\mathcal C\). Absolute values do not depend on which endpoint is listed first. For copy i and its private link x let \(b_{ui}\) be its conditional tilt axis mapped by \(O_{ui}\) to the staple coordinates. Define \(b_{zi}\) likewise. Use any fixed measurable axis at zero tilt. These axes depend only on links outside both private links in each copy. Say u is good if in at least one copy
\[
             \|\operatorname{proj}_{b_{ui}^\perp}\delta u\|
                                      \ge \varepsilon/\sqrt B ,    \tag{7}
\]
and define good z in the same way. Let E denote the event that both are good.

Fix the first copy. In the second copy condition on all links except \(u'\). A unit direction perpendicular both to \(b_{u1}\) and to the second conditional axis for \(u'\) exists in four real dimensions. Failure of the u test already for copy one forces the projection of \(u'\) into an interval of radius \(\varepsilon/\sqrt B\) centered at the projection of u. Its probability is at most \(1/32\). The direction can be chosen after conditioning since it does not depend on \(u'\). Apply the same argument separately at \(z'\). Thus the probability of \(E^c\) given the first copy and prefix is at most \(1/16\). Interchanging the copies gives the same bound. This argument is in the original complete pair law, before conditioning on unordered values. As \(A(u)\) depends only on \(\mathcal C,u\), it follows that
\[
 \begin{split}
      [|\delta A|^2\,\mathbf1_{E^c}]
        &\le 2[(|A(u)|^2+|A(u')|^2)\mathbf1_{E^c}]
          \le a_{je}/4,\\
      [|\delta A|^2\,\mathbf1_E]&\ge(7/8)\,2a_{je}.                 \tag{8}
 \end{split}
\]
This step does not assume regularity of the increment or independence between the two good events.

**Restoring the private links.** Now condition on all but the four private variables, two per replica. Both E and the weight are fixed. On E choose a successful copy for u using only this exterior. In its x sphere choose the transverse direction corresponding to the projection in (7) divided by its norm. Reflection of this coordinate preserves the tilt. With probability at least \(31/32\) its absolute value is at least \(\varepsilon/\sqrt B\). Between the two reflected choices, at least one gives
\[
                 |\delta u\cdot\Delta S_u|\ge\varepsilon^2/B
\]
regardless of the common offset or the value of the other x variable. Thus the conditional probability is at least \(31/64\). The corresponding assertion for z involves only the two y variables, independent given the exterior. Since \(\beta/B\ge1/7\), the conditional expectation of \(|\alpha\zeta|\) on E is at least \((31/64)^2\tanh^2(\varepsilon^2/14)\). By (8), the mean of \(t_{\rm abs}\) with probability weight \(|\delta A|^2/(2a_{je})\) in brackets is at least \(c_*\). The root mean square dominates this mean. This proves (6).

### 4. What the absolute chord estimate loses

For comparison, replace the expectation in the last line of (2) by the expectation of the absolute product, apply the increasing \(\tanh\) to half of the resulting nonnegative number, and call it \(t_{\rm ch}\). Use its root mean square \(r_{\rm ch}\) under the same weight as in (6). Then
\[
 \begin{split}
 r_{\rm ch}&\ge\frac78\tanh(c_1/B),\qquad
 c_1=\frac{(7/8)^2\varepsilon^4}{4\cdot49}.                         \tag{9}
 \end{split}
\]
In contrast to (3), the hidden variables in (2) are integrated at intermediate pins. The projected directions in (7) for the ordinary draws need not be transverse there. Only the chord lengths will be used.

For any direction the one-dimensional marginal density of a tilt at most \(6\beta\) is bounded by \(256 B\). For \(\kappa<1\) this again follows directly. Otherwise, on the slice at scalar t of radius \(r=\sqrt{1-t^2}\), bound the spherical weight by \(e^\kappa\exp(-\kappa|r\omega-b|^2/2)\) with b the projection of the unit tilt axis into the remaining three coordinates. The average exponential on the two-sphere is at most \(\min(1,8/(\kappa r^2))\). If \(|b|\ge r/2\), integrate the uniform angular cosine, obtaining the bound \(1/(2\kappa r|b|)\) after discarding \(e^{-\kappa(r-|b|)^2/2}\). If \(|b|<r/2\), use \(e^{-\kappa r^2/8}\). The Haar factor \(2r/\pi\) and the preceding cap estimate give the claimed constant using \(r\min(1,8/(\kappa r^2))\le\sqrt{8/\kappa}\).

Consequently in each chord law, after fixing the other variables in the hidden replicas and integrating x and y in just one of them, the absolute product has expectation at least
\[
          (7/8)^2\,|\delta u|\,|\delta z|\,\varepsilon^2/B^2.
\]
Each exceptional scalar interval of radius \(\varepsilon/B\) has probability at most \(1/8\), and the two private variables are conditionally independent. On the outer pair event E both chord lengths are at least \(\varepsilon/\sqrt B\). The displayed estimate now holds for every b,c in (2) at that outer pair, irrespective of how E was checked. Multiply by \(\beta^2/4\), use \(\beta/B\ge1/7\) and apply (8) to obtain (9). The chord bound is deliberately weaker than (6).

### 5. Consequences for a complete row and the physical threshold

Let the raw J and \(S_*\) lists have m and n entries. Put \(V=[|H|^2]\) and \(Y_*=[|E[H\mid\mathcal E,S_*]|^2]\). If \(V>0\), let j be the last row for which \(a_{j1}>0\). The initial reveal martingale of H then makes H measurable given \(\mathcal E,u_{\le j}\), up to null sets in brackets. It is not measurable given \(\mathcal E,u_{<j}\). At each finite cutoff the additional \(z_{<e}\) have strictly positive conditional density relative to their product Haar reference given \(\mathcal E,J\). Thus they cannot turn a nonconstant function of \(u_j\) at a fixed earlier history into a constant one on a set of full conditional measure. Equivalently, the posterior laws of \(u_j\) before and after those additional pins are equivalent at almost every such history. Hence \(a_{je}>0\) for **all** e. This argument uses only the final active row and survives exact tree pruning in the signed method. Unsigned replacements may give a positive price even to a column where the actual signed prediction vanishes.

For the matrices consisting everywhere of these respective unsigned replacements, (6) and (9) yield
\[
     \|\mathsf R_{\rm abs}\|_{2\to2}\ge c_*\sqrt n,\qquad
     \|\mathsf R_{\rm ch}\|_{2\to2}\ge
                      \tfrac78\tanh(c_1/B)\sqrt n.                  \tag{10}
\]
The norm dominates any row norm. If some columns use exact signed zeros or other methods, count in (10) only the columns of this row still using the indicated replacement. For the direct column sum of SEED20b §2 one also has
\[
        \sum_e \left(\sum_j r_{{\rm abs},je}\sqrt{a_{je}}\right)^2
                  \ge c_*^2 n (V-Y_*).                             \tag{11}
\]
Indeed \(\sum_j a_{je}\) is the remaining variance of H after \(z_{<e}\), at least \(V-Y_*\), by the martingale identity. Use the square of a sum of nonnegative numbers. This last inequality is about that particular upper estimate and does not exclude other refinements of SEED20b (8).

Since \(n\asymp s^3\) for the raw surface fits, even for \(w,d\) proportional to s the assignment replacement eventually loses any contraction in the matrix norm test whenever \(V>0\). The chord replacement does so if also \(\beta=o(s^{3/2})\). No relation between the issued \(\beta\) and s is needed for the first statement. Neither result rules out \(V\le W_h/7\) already, or contraction by the signed ratios. The comparison concerns ratios with the true \(a_{je}\) denominators.

### 6. Sign and normalization at legal Wilson prefixes

The following kernel check uses \(w=d=1,\ l=h+2<D\), outside the distance assumptions of §§3–5. Take a bulk patch on the positive time facets of \(S_*,J,R\) at consecutive times. Write \(e_0\) for the time step and \(e_1,e_2,e_3\) for spatial steps. For a base y at the earliest of these times set
\[
       u=U_1(y+e_0),\qquad v=U_0(y+e_1),\qquad z=U_0(y+2e_1).
\]
Reveal u last on J, and z next to last with v last on \(S_*\). Thus at this crossing only these three links among the two lists remain free. No face contains both u and z. The faces of u meet only these three slices, and those of v,z meet only \(S_*,J\). In particular further free links strictly inward have no such face. Use conditional densities at the following pins, interpreted by continuity for the kernel.

Take the other patch links equal to the identity except as follows. Choose \(\varepsilon_0=\pm1\) and set \(U_1(y+e_1)=\varepsilon_0 I\). Set the four parallel neighbors of v at offsets \(\pm e_2,\pm e_3\) two each to I and \(-I\). For u choose its parallel neighbors at offsets \(\pm e_2,\pm e_3,+e_0\), and for z those at offsets \(\pm e_2,\pm e_3,+e_1\). In each of these five-element lists use
\[
                  I,\ -I,\ I,\ \exp(2\pi a/3),\ \exp(-2\pi a/3)
\]
in some order with a fixed imaginary unit quaternion a, taking the \(+e_0\) neighbor of u to be I. Both lists sum to zero. The assigned links are distinct. The transverse connecting links for these single-link terms are identity. The two shared faces have real parts \(\operatorname{Re}(v u^{-1})\) and \(\varepsilon_0\operatorname{Re}(z v^{-1})\), by multiplying around the squares based at y and \(y+e_1\). All other linear fields on these three links cancel. Values of other pins away from the patch do not enter the kernel.

Therefore the conditional three-link density is proportional to
\(\exp(\beta v\cdot(u+\varepsilon_0 z))\).
With \(Z(k)=\int e^{k x_1}\,dx\) on the unit quaternion sphere and \(m(k)=Z'(k)/Z(k)\),
\[
      p(u,z)=\frac{Z(\beta |u+\varepsilon_0 z|)}{Z(\beta)^2},
       \qquad E[u\mid z]=\varepsilon_0 m(\beta)^2 z .               \tag{12}
\]
To check the normalization integrate u and z first, obtaining \(Z(\beta)^2\) at every v. The individual u,z laws are Haar. The regression follows by two successive linear-tilt means. Thus for every nonzero linear test the actual squared prediction ratio is \(m(\beta)^4\).

Here \(w=1\) makes H equal g of SEED19b. At the indicated prefix the only incident term at u reaching R is the upward temporal face with the parallel link \(r=U_1(y+2e_0)=I\) on R. The two joining links are identity. The derivative of \(\operatorname{Re}(u r^{-1})\) at \(r=I\) in the standard imaginary frame is \(\operatorname{Im}u\). All other terms in H are fixed given the prefix, including the inward centering. The actual increment is therefore \(\beta(v_0)_r\operatorname{Im}u\) in this frame wherever the earlier field is defined. The kernel check does not require this block to be nonzero. It yields the stated linear ratio for this increment if the block is nonzero, without assigning positive probability to exact pins.

At \(u=z=b,\ u'=z'=-b\) for an imaginary unit b, use **these** orders in the signs. Direct substitution gives
\[
        \Omega=2\varepsilon_0\log Z(2\beta),\qquad
        \theta=\varepsilon_0\frac{Z(2\beta)^2-1}{Z(2\beta)^2+1}.
                                                                        \tag{13}
\]
In the chord formula the mixed derivative is \(4\varepsilon_0\beta^2\) times the variance of \(v\cdot b\) in the tilt with scalar parameter \(\beta((2b_1-1)+\varepsilon_0(2c_1-1))\), where \(b_1,c_1\) now denote the two interpolation coordinates. Its double integral gives (13) by the fundamental theorem of calculus. At small coupling \(Z(k)=1+k^2/8+O(k^4)\) from the Haar second moment. Hence \(\Omega=\varepsilon_0\beta^2+O(\beta^4)\) and the regression coefficient in (12) is \(\varepsilon_0\beta^2/16+O(\beta^4)\). These check the orientation, the factor of two in (2) and the distinction between a pointwise odds test and a normalized directional prediction.

### 7. The signed estimate still needed

Use SEED20b (5) on the full lists with \(\mathsf R_D=(r_{je}(D))\) from (4), choosing separated neighborhoods for each entry, or use the exact matrix (1). In the following formula take \(w,d\ge1\) with no common face for the entries using the staple identities. In particular \(d\ge2\) suffices. Other entries can retain the original exchange test. On each doubling the resulting upper bound is
\[
    B_{h,l}\le \min(1,\|\mathsf R_D\|^2)V,\qquad
                  V=B_{h,h+w}.                                     \tag{14}
\]
At a compressed terminal the same inequality holds by projection. The norm is on the two finite Euclidean lists. For example at \(d\) a fixed fraction of s, signed root mean square entries at most \(c d^{-3}\) imply a bound \(c\sqrt{mn}/d^3\) on this norm. One needs an amplitude and \(V/W_h\) allowing the product in (14). The field is fixed before choosing the later reading and no estimate here replaces V by \(W_h\).

## Not done / not checked

**GAP:** A sufficient input under the observation and starting conditions of SEED19 (19)–(20) is
\[
     \sum_{q<K}(h_{q+1}/s)^3
      \left(\min(1,\|\mathsf R_{D,q}\|^2)V_q-W_{h_q}/7\right)_+
                                        =o(1).                      \tag{15}
\]
The unsigned obstructions isolate a loss of information in particular upper bounds. They give no sign for (15). At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) keep the actual coupling, masks, earlier field, fixed-index cutoff limit and prescribed outer returns. The other terms in SEED16 (15) remain separate. No mass gap conclusion follows.

## Resume here

Try a quantitative estimate of each **signed** conditional assignment in (4) when its neighborhood reaches a fixed fraction of the distance to the other entry. The product must be averaged with its actual force weight. Taking absolute values of the two hidden local responses at the outset encounters (6) at every width.
