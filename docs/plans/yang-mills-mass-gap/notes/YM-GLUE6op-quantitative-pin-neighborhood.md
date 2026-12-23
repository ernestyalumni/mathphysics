# YM-GLUE6op. Quantitative gauge-invariant pin event for the antipodal odds

## Result

At \(s=2\), \(\beta=11949/5000\), and the eight required pins of GLUE6o (9ed3014dc), six gauge-invariant chordal constraints suffice for a quantitative adverse pin event. Its probability has a strictly positive lower bound under every exterior Wilson condition outside the read box. The associated lower bound on the conditional 81st-moment root exceeds \(1/2560\). The estimate developed here falls short of both \(1/79\) and \(2/131\), even with the conditional density penalty removed from its probability certificate.

This is a prospective analytic estimate, pending independent review; it uses the accepted mathematical calculations of GLUE6o (review 457647a74). It does not establish failure of the moment tests at the target coupling.

## 1. Twenty vertices and six unconstrained gauge-fixed links

Keep the site coordinates \(h=(2,-1,0,0)\), \(b=h-t+x\) of GLUE6o. Let \(k\) range over \(u,v\), and let \(l\) be the other transverse direction when it appears. All pinned links read by the marked staples in GLUE6o (3) are in the following list, with duplicates removed.

| Staple group | New links in the list | Count |
|---|---|---:|
| Negative transverse of \(D\) | \(U_k(b-k), U_t(b-k), U_k(b-k+t)\) | 6 |
| Shared negative \(x\) of \(D\) | \(U_x(h-t), U_t(h-t)\) | 2 |
| Negative transverse of \(X\) | \(U_k(h-k), U_x(h-k)\) | 4 |
| Negative transverse of \(T\) | \(U_t(h-k), U_k(h-k+t)\) | 4 |
| Shared positive time of \(X\) | \(U_t(h+x)\) | 1 |
| Negative time of \(R_k\) | \(U_k(h-t), U_t(h-t+k)\) | 4 |
| Negative \(l\) of \(R_k\) | \(U_k(h-l), U_l(h-l+k)\) | 4 |

For example \(U_k(h-k+x)=U_k(b-k+t)\) is already counted in the first row. The negative \(x\) partners of \(T,R_k\) are on the separator and hence need no common pin constraints. The four integrations over \(W_k,J_k\) remain exact for arbitrary other pins. They meet the source or hidden set in just their one marked square each. No other pinned link needs to be controlled for this factorization.

The 25 links in the table form a connected undirected graph with 20 vertices (orientation only determines the gauge product convention). Choose the six cotree links
\[
 U_t(b-v),\quad U_x(h-u),\quad U_x(h-v),\quad
 U_v(h-v+t),\quad U_u(h-v),\quad U_v(h-u).                       \tag{1}
\]
To check the tree explicitly, attach \(b,h-t\) to \(h\) via the second row and connect \(h+x\) to \(b\) through the negative \(u\) staple of \(D\). The two retained edges of its negative \(v\) staple attach \(b-v,h+x-v\). The third row with (1) removed attaches \(h-u,h-v\) to \(h\). The fourth attaches \(h+t-u,h+t,h+t-v\) by the three retained edges. The fifth attaches \(h+x+t\). The sixth attaches \(h-t+k,h+k\) for each \(k\), and the last row attaches \(h-l+k\) to \(h+k\). Thus the remaining 19 edges are a spanning tree. The prescribed negative signs are on the first, third, fifth and sixth edges of (1); the tree target is identity. In particular every cotree link in (1) belongs to exactly one of the marked squares, never to a square shared by two marked hidden links.

Fix the gauge along this tree, rooted at \(h\), by parallel transport of its actual links. Write \(Z_i\) for the resulting cotree quaternions and \(z_i^*\in\{1,-1\}\) for their prescribed centers in the order (1). The event
\[
 \mathcal E(\delta_1,\ldots,\delta_6)=
 \{\,|Z_i-z_i^*|\le\delta_i\text{ for each }i\,\}               \tag{2}
\]
uses the Euclidean chord of the unit sphere in four real coordinates. It is gauge invariant under every ambient vertex gauge, since the fixed-gauge cotree variables change by simultaneous conjugation at the root and the centers are central quaternions. Equivalently each condition measures the holonomy of the corresponding rooted fundamental cycle. This uses only the listed pinned links. Their number and constraints do not grow with the surrounding free mask.

The GLUE6j odds are gauge invariant as a function of the common pins. Applying the same vertex gauge to the source, hidden and separator links preserves Haar measures and the action, and bijects the admissible separator priors. Thus the comparison below can use the tree gauge without making a gauge choice in the actual exterior law.

## 2. Exact action error and relative variance comparison

Work at a fixed pin assignment in (2). Choose the same separator experiment as GLUE6o, using arbitrary opposite reference values \(\pm w\) for \(V\), independent Haar for \(W_k,J_k\), and identity for the remaining separator links, all in the tree gauge. Replace each of the six cotree values by its prescribed center *only in its one marked square*. Keep the actual values in every other term of the Wilson action. For each corrected term the change in its scalar part is at most \(\delta_i\), by invariance of the Euclidean chord under multiplication by unit quaternions. Hence the difference in full exponents before normalization is bounded by
\[
                            \epsilon=\beta\sum_i\delta_i.          \tag{3}
\]
After the hidden-link integrations and change of variables from GLUE6o, the corrected experiment is exactly the factorized experiment (3) of that note. All other links and pins remain arbitrary in its \(F\). In particular dependence of \(F\) on \(D\) still comes through only its three positive spatial squares, which is the uniform source-mean bound needed in the covariance proof. Replacing these six terms is an auxiliary comparison for the fully normalized local joint law, not a replacement of the conditional source weight in the actual kernel.

Write \(P_0\) for the corrected normalized experiment at some \(w\), and \(P=e^{\Delta}P_0/Z\) for the true normalized experiment with the same separator reference. Here \(|\Delta|\le\epsilon\) on the original variables and \(Z=E_0e^\Delta\). The same measure inequalities apply to its projected variables. For any real square-integrable \(f\),
\[
   e^{-\epsilon}\operatorname{Var}_0 f
   \le Z\operatorname{Var}_P f
   \le e^{\epsilon}\operatorname{Var}_0 f,                         \tag{4}
\]
using infimum over constant centers. Thus if separate source and separator observables have unit variances under \(P_0\) and correlation \(r_0>0\), apply (4) to their sum and difference. Their true variance ratio satisfies
\[
 \frac{\operatorname{Var}_P(f-g)}{\operatorname{Var}_P(f+g)}
       \le e^{2\epsilon}\frac{1-r_0}{1+r_0}.
\]
When the right side is less than one, polarization and the arithmetic-geometric mean inequality for the two variances give
\[
 \operatorname{Corr}_P(f,g)
 \ge \frac{1-e^{2\epsilon}(1-r_0)/(1+r_0)}
          {1+e^{2\epsilon}(1-r_0)/(1+r_0)}
 =\tanh(\operatorname{atanh}r_0-\epsilon).                          \tag{5}
\]
There was no need to bound either observable's supremum, or to keep a conditional covariance centered at the old law.

GLUE6o (8)–(9) in fact bounds below the supremum over \(w\) of the correlation between \(D\cdot w\) and the sign. To see this, take its \(R\) in the upper bound (8) to be that supremum of absolute correlations, and use the same variance estimate and signed lower bound. In particular some \(w\) has correlation larger than \(r_*=97/521\) in the corrected experiment. This selection may depend on the pin assignment, as permitted by the arbitrary separator prior. Equation (5) and GLUE6j (4) on the true experiment now prove
\[
 q_M(z)\ \ge\ Q(\bar\delta)
  :=\sinh^2\!\left[(\operatorname{atanh}(97/521)-6\beta\bar\delta)_+\right],
 \qquad \bar\delta=\frac{1}{6}\sum_i\delta_i,                    \tag{6}
\]
whenever the required pins are present and (2) holds. Both the event and the lower bound are independent of all other common pins. This is a comparison for the odds, which permit choosing the separator prior, rather than a claim about the actual stationary choice of separator values.

## 3. A conditional probability with its normalization

For any \(0<r\le2\) let \(C(r)\) denote Haar measure of the corresponding chordal cap on SU(2). In angle coordinates,
\[
       C(r)=\frac{\theta-\sin\theta\cos\theta}{\pi},
       \qquad \theta=2\arcsin(r/2).
\]
Write \(K=6\beta\) and \(Z_\mathrm{tilt}(r)=\int e^{r\operatorname{Re}U}\,dU\). Conditional on all other links, the single-link Wilson law is a spherical tilt of field length at most \(K\). Its density relative to Haar is at least \(e^{-K}/Z_\mathrm{tilt}(K)\). Indeed the exponent is bounded below by \(-K\); the normalizer increases with the field length by symmetry and convexity. The bound applies to arbitrary exterior pins and all other current link values.

In that conditional law a rooted cotree variable differs from the original link by fixed unit-quaternion factors on its left and right, reads no other cotree link in the transformation, and preserves Haar. Thus the conditional probability of its cap in (2), even given every other link, is at least \(C(\delta_i)e^{-K}/Z_\mathrm{tilt}(K)\). Fixing an outside-box condition does not fix any of the six cotree links. Removing the six cap indicators successively by the conditional expectation tower is legitimate since all the others, including the tree used to define their centers, are measurable in each such conditioning. This requires no conditional independence of the six links and produces
\[
 \Pr_\mu(\mathcal E\mid U_{B(C)^c}=\omega)
 \ge P_*(\delta_1,\ldots,\delta_6)
 :=\prod_{i=1}^6 C(\delta_i)
           \left(\frac{e^{-K}}{Z_\mathrm{tilt}(K)}\right)^6 .       \tag{7}
\]
The event is local and the bound holds for every exterior pin assignment in the ordinary Wilson conditional law. In particular it pays for the signed cycle constraints and does not merely use raw Haar probability. By (6) the conditional moment obeys
\[
 \left(E_\mu[q_M^L\mid U_{B(C)^c}=\omega]\right)^{1/L}
 \ \ge\ Q(\bar\delta)P_*(\delta_1,\ldots,\delta_6)^{1/L}.       \tag{8}
\]
The same tower gives product lower bounds for factors on disjoint read boxes, with gauge-transformed or reflected constraints when appropriate. It does not give a lower bound for the product of obstacles on arbitrarily overlapping reveal paths.

## 4. Exact strict margins and limitation at \(L=81\)

Choose \(\delta_i=1/500\). Then \(\epsilon=6\beta/500<.029\) and \(97/521>.186\). By the subtraction formula for hyperbolic tangent the correlation in (5) is larger than \(.186-\tanh(.029)>.157\). Thus (6) gives \(Q(1/500)>1/40\). The angle in the definition of \(C(r)\) is at least \(r\); integrating \((2/\pi)\sin^2 t\) just up to \(r\le.01\), with \(\sin t\ge.99t\), yields \(C(r)>r^3/5\). Also \(Z_\mathrm{tilt}(K)\le e^K\) and \(2K<30\); since \(e<3\), \(e^{-2K}>3^{-30}>10^{-15}\). Equation (7) at the given radii is therefore strictly greater than \(10^{-144}\). In (8), using \(64^9=2^{54}>10^{16}\), this proves the explicit lower bound
\[
                 \left(E_\mu[q_M^{81}\mid\omega]\right)^{1/81}
                              > 1/2560.                            \tag{9}
\]
A lower bound on event probability sufficient using merely \(q>1/40\) would be \((40/79)^{81}\) or \((80/131)^{81}\) for the two budgets, respectively. The simple certified probability exceeds neither threshold.

There is also an exact limit on what the particular certificate (8) can attain as its six radii vary. This is a statement about the certificate, not about the actual probability or moment. Even substitute 1 for its Wilson density penalty. Since \(\operatorname{atanh}(97/521)<.19\) (bound the power series after its first term by \(x^3/[3(1-x^2)]\)), if \(\bar\delta\ge.01\) then \(Q(\bar\delta)\le\sinh^2(.05)<1/79\). If \(\bar\delta<.01\), each \(\delta_i\le.06\), and \(2\arcsin(\delta_i/2)\le1.001\delta_i\). Hence
\[
 C(\delta_i)\le\frac{2(1.001)^3}{3\pi}\delta_i^3
                  <\frac{\delta_i^3}{4},
 \qquad
 \prod_i C(\delta_i)<\left(\frac{\bar\delta^3}{4}\right)^6
                       <\left(\frac{1}{4\cdot10^6}\right)^6,
\]
where the product uses arithmetic-geometric mean. Also \(Q(0)=9409/262032<1/27\). The optimistic certificate is bounded by
\[
 Q(\bar\delta)\left(\prod_i C(\delta_i)\right)^{1/81}
   < \frac1{27}(4\cdot10^6)^{-2/27}<\frac1{79}<\frac2{131}.       \tag{10}
\]
For the middle strict comparison, \((79/27)^{27/2}<3^{27/2}<2\cdot3^{13}<4\cdot10^6\). Thus changing the sizes of the six caps, including allowing unequal radii, cannot alone overcome the perturbation/probability loss of this argument. The proof gives a reason to seek stronger channel stability or a larger adverse event instead of just the pointwise normalization.

## Scope

The explicit local probability is uniform even under the outside-box conditions of GLUE6j (8). It is lower than the probability needed to force the proposed 81st-moment budgets to fail using this estimate. No statement is made about the actual GLUE6m thermal ratios, the best probabilities of adverse pin assignments, or the actual path product in GLUE6n. The event uses the fixed target coupling and eight prescribed pins, with reachability supplied by GLUE6o rather than any new reveal-order theorem. All calculations are analytic and no hardware run or new measurement is involved.
