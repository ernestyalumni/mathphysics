# YM-SEED25. Centered polynomial tests of fresh Wilson loops

## Result

Consider the original full output skin S in SEED20b. Three estimates apply to the actual force.

* In the dyadic order of SEED24b the true polynomial Gram cost outside the centered cap problem is bounded in mean per output by \(C V(t\sqrt L)^{-1/2}\) for the loop cap \(c\le t\). This includes prefixes on which the cap itself is rare.
* At a positive fraction of the original positions, fixed-degree centered tests inside this cap have a strict variance loss. For degree r the guaranteed fractional loss in the bound by V is \(c_r\sqrt L/\beta^{2r}\). This tends to zero. It also applies to the full polynomial test.
* In a fresh-square order a different estimate, (12), makes the mean true polynomial cost \(o(V)\) at fixed degree under a single uniform integrability condition on the incoming force. The proof stops before a bad input reading. It never compares one fresh input increment with a uniform lower bound.

All three conclusions concern the sum over the inputs and **mean** over the outputs, with the actual incoming weights. A small mean alone permits an order-one transfer.

## Labels

**Conjectured** pending independent review. **Source-claims** for the earlier Wilson estimates specified below. The PI supplied the cap decomposition. Same-family collaborators contributed the stopping test, the conditional variance comparison and the fresh-loop estimates. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED4-first-mask SEED6-signed SEED11-propagated SEED19-field SEED20b-swaps \
    SEED22-information SEED23b-modes SEED24-angular SEED24b-surface
do
    git show c654bd1d8:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The same field and the true Gram costs

Use the periodic SU(2) Wilson law and the skins of SEED19 §1 and SEED20b (1). The observations are
\(\mathcal D=(t_{\rm obs},B_Y,C,\sqrt{t_{\rm obs}}\,U+G)\),
\(\mathcal E=(\mathcal D,R)\). R is the earlier complete skin, J the next complete skin and S the farther complete skin at additional distance d from J. At the terminal step project down from the full X to its specified reading as in SEED20b. Keep the field and measure
\[
 H=E[v_0(K^--E[K^-\mid R])\mid\mathcal E,J],\qquad
 [f]=\tfrac12\int_0^T E[\sigma^2 f]\,dt_{\rm obs},\qquad V=[|H|^2].
\]
The multiplier is known given the history. The time interval may extend to infinity by nonnegative integration. Assume \(0<V<\infty\), with all unnormalized claims trivial at zero.

Fix any deterministic order of J. At output e with preceding S readings P let
\[
 \mathcal C_j=(\mathcal E,P,u_{<j}),\qquad
 A_j=E[H\mid\mathcal C_j,u_j]-E[H\mid\mathcal C_j],\quad
 a_j=E[|A_j|^2\mid\mathcal C_j],\quad a_{je}=[a_j].
\]
Write p for the conditional law of the fresh output given \(\mathcal C_j\) and \(T_j=E[A_j\mid\mathcal C_j,z_e]\). The incoming square is \(a_j\) **before** bracket integration. At fixed prefix replace the fresh raw link by a loop w obtained by translating and possibly inverting that link. These are orthogonal maps of the quaternion sphere and preserve the space of polynomial restrictions of degree at most r. Use this space with its true \(L^2(p)\) inner product. Denote by M the squared projection of \(T_j\) there, summed over its real components. Thus \([M]=M^{\rm p}_{je}(r)\) of SEED24. Constants have zero pairing.

Put \(c(w)=1-\operatorname{Re}w=|w-1|^2/2\), \(E_t=\{c(w)\le t\}\) and \(\pi=p(E_t)\), for \(0<t\le2\). Write g for the squared projection in \(L^2(p)\) onto tests supported on \(E_t\), polynomial there and centered under the cap law. Thus \(g=\pi M^\circ\), where \(M^\circ\) uses the conditional probability on the cap. Both M and g are bounded above by \(a_j\). Put
\[
 b_{je}=E[|A_j|^2 c(w)\mid\mathcal C_j],\qquad
 \mu_{je}=E[c(w)\mid\mathcal C_j],\qquad
            D_e=\sum_j[b_{je}+a_j\mu_{je}].                         \tag{1}
\]

### 2. Separating the exceptional observations

Enlarge the global space by allowing arbitrary tests on the complement and a separate constant on the cap. By centering, the cost of that constant is at most \((1-\pi)E_p[|T_j|^2 1_{E_t^c}]/\pi\). Adding the complement and using conditional Jensen gives
\[
 M\le g+\pi^{-1}E[|A_j|^2 1_{E_t^c}\mid\mathcal C_j].
\]
For \(\pi\ge1/2\) use \(1_{E_t^c}\le c/t\). For \(\pi<1/2\) use \(M\le a_j\) and \(\mu_{je}\ge t/2\). Consequently
\[
 M\le 1_{\{\pi\ge1/2\}}g+2(b_{je}+a_j\mu_{je})/t.                  \tag{2}
\]
There is no assumed ordering of M and g.

Use \(n=|S|\asymp s^3\) in links, \(\beta\ge1\) and
\(L=\lfloor\min(d/8,\sqrt s,\sqrt\beta)\rfloor\) sufficiently large. In the dyadic stage at height increment q in SEED24b §4, keep the previously chosen positions fixed and integrate their values. All k remaining candidates use the same \(A_j,a_j\). With the same function \(B(P)\) of the revealed links as in SEED24b (5), the disjoint rectangles give
\[
 \sum_{e\ {\rm available}}E[c(w_e)\mid\mathcal E,J,P]\le q B(P),
 \qquad \sum_{e\ {\rm available}}\mu_{je}\le q B(P).
\]
The second inequality follows by conditioning down. It uses the uniformity in J of the first right side. Apply the first inequality to \(|A_j|^2\), the second to \(a_j\), then the conditional martingale identity SEED24b (9) and (6). This gives
\[
 \sum_{e\ {\rm available}}D_e
          \le 2q[B(P)|H|^2]\le C q n V/\sqrt L.                     \tag{3}
\]
Choose a minimizer of \(D_e\) at every step with deterministic ties. This choice precedes observation of the field, and is common to all t and r.

Write \(\mathcal I\) for the union of the dyadic stages. At each such position the excess in (2) summed over j after integration is at most \(V\min(1,Cqn/(k t\sqrt L))\). Indeed the sum of the incoming \(a_{je}\) is at most V. With \(\epsilon=1/(t\sqrt L)\), use \(\min(1,x)\le x^{3/5}\) and sum over \(k\le C n/q\). Divide by n to obtain the stage bound \(C V\min(1/q,\epsilon^{3/5}q^{1/5})\). Split the dyadic sum at \(\epsilon^{-1/2}\). The remaining potentially nonzero positions cost \(C V L/s\) by SEED24b (7), which fits for \(t\le2\). Thus
\[
 \boxed{\displaystyle
  \frac1n\sum_{e,j} M^{\rm p}_{je}(r)
 \le \frac1n\sum_{e\in\mathcal I,j}[1_{\{\pi\ge1/2\}}g]
                 + C V\min(1,\sqrt\epsilon).}                        \tag{4}
\]
For instance \(t=L^{-1/4}\) gives an error \(O(V L^{-1/8})\). This choice of t can be much larger than the typical elementary plaquette cost.

### 3. A finite loss inside the cap

Take \(r\ge1\). On \(\pi\ge1/2\) write the optimizing projection as
\(Q=1_{E_t}(F(w)-E_p[F\mid E_t])\),
where F is a vector polynomial with Haar mean zero. Put \(b^2=\int|F|^2\,d{\rm Haar}\). In this fixed-degree space the Lipschitz norm is at most \(C_r b\) by finite dimensionality and summing component squares. Since \(g=E[A_j\cdot Q\mid\mathcal C_j]\), comparison at the identity and Cauchy give
\[
 g^2\le C_r b^2(b_{je}+a_j\mu_{je}),\qquad
                      a_j-g\ge c_r\beta^{-2r} b^2 .                \tag{5}
\]
For the first inequality use \(|Q|\le C_r b(\sqrt{c(w)}+\sqrt{\mu_{je}/\pi})\).

For the second, \(a_j-g=E[|A_j-Q|^2\mid\mathcal C_j]\). Condition on the history and all raw links except the fresh one. This fixes \(A_j\), including its evaluated input link, and the isometry to w. The remaining distribution has Haar density proportional to \(e^{h\cdot w}\), \(\kappa=|h|\le6\beta\), by the six incident faces. The extra noise and labels have no dependence on this link once the other links are fixed. At least a third of the mixing mass has probability at least \(1/4\) on \(E_t\), since the mixture has probability at least half.

Rotate the mode of one such tilt to 1, taking any rotation at zero. Let \(\lambda=\sqrt{1+\kappa}\). In the rotated stereographic coordinates \(x=\lambda\,\operatorname{Im}w/(1+\operatorname{Re}w)\) the tilted density against Lebesgue measure is bounded above by an absolute constant. This follows from the angular ball of radius \(1/\lambda\) in the normalizer and the Jacobian \(C\lambda^{-3}(1+|x|^2/\lambda^2)^{-3}\). Some fixed ball \(|x|\le R_*\) carries probability at least \(7/8\) uniformly. For large \(\kappa\) this follows by radial integration of \(\sin^2\theta\,e^{-\kappa(1-\cos\theta)}\) outside angular radius \(C/\lambda\), and for bounded \(\kappa\) by comparison to Haar. The cap intersects this ball in mass at least \(1/8\).

For any scalar polynomial restriction f of degree at most r and any constant a, the rotated \(f-a\) takes the form
\[
                 P(x/\lambda)/(1+|x|^2/\lambda^2)^r ,
                 \qquad \deg P\le2r .
\]
The coefficient norm of P bounds the Haar norm of \(f-a\) up to \(C_r\), since each rational monomial is bounded on the entire chart. Scaling the coefficients to \(P(x/\lambda)\) costs at most a factor \(\lambda^{2r}\) in this reverse estimate. On the ball, the squared integral of the scaled polynomial over the cap with the tilted density is at least a constant times its squared coefficient norm. Otherwise polynomials of unit coefficient norm converge along a subsequence uniformly there to a nonzero polynomial. The density bound and vanishing integral would force a zero set of positive volume, impossible by univariate root counting and Fubini. The denominator is bounded on the ball. Apply this argument to each component with the constant absorbing the fixed \(A_j\) and the cap center. The Haar norm dominates the norm of the Haar-centered component. Integration of the good tilts proves (5).

The \(q=1\) stage has at least \(c n\) positions for large s. Throughout its first half, (3) gives \(D_e\le C V/\sqrt L\). For
\(G_e=\sum_j[1_{\{\pi\ge1/2\}}g]\), Cauchy in (5) over histories and j gives
\[
 G_e^2\le C_r\beta^{2r}D_e(V-G_e),\qquad
               G_e\le (1-c_r\sqrt L/\beta^{2r}) V .                \tag{6}
\]
In the second step distinguish \(G_e\le V/2\) and its complement. One can replace V in the first inequality by \(\sum_j a_{je}\) throughout the difference. Taking \(t=2\) proves the full polynomial version. No relative loss of constant order follows at growing coupling.

### 4. A second order with a normalized response test

Use a **separate** S order, the tree and fresh elementary squares of SEED6 §6. The facet construction applies to S by translation and its side length. Take J and R far enough from S that the tree vertices avoid their pins. At tree readings \(T_j=0\) by gauge rotation at a new vertex. At a chord use its fresh elementary square w. Its cost \(c=c(w)\) is the cost of a single plaquette. Write \(\mathbb P\) for the ordinary Wilson law on all raw links. Given \(C_j^0=(R,P,u_{<j})\), the extra \(\mathcal D\) has no effect on the conditional joint law of \(u_j,z_e\), by separation at R.

At each of these prefixes let
\[
 D_j^* = E_{\mathbb P}[e^{\beta c/2}\mid C_j^0],\qquad
 I_j = D_{\rm KL}\!\left(
      \mathcal L(u_j,z_e\mid C_j^0)\ \middle\Vert\
      \mathcal L(u_j\mid C_j^0)\otimes p\right).                     \tag{7}
\]
Use the same coordinates on both sides, either raw z or w. In particular \(I_j\) is a function of the realized prefix, before averaging. If \(D_j^*\le B,\ I_j\le\delta,\ B\ge2,\ \beta\ge 2\log(16B)\), then
\[
              \max(M,1_{\{\pi\ge1/2\}}g)
                \le C_r(1+\log B)^{8r}\sqrt\delta\ a_j .           \tag{8}
\]
The bound holds on this event for the actual direction, uniformly over the force size and the conditional cap probability in the indicated range.

We prove the normalization estimate. For any scalar unit test f under p, polynomial on the whole sphere or supported on the cap of mass at least half and polynomial there, one has
\[
                       E_p |f|^4\le C_r(1+\log B)^{16r}.           \tag{9}
\]
Put \(R_*^2=2\log(16B)\) in this section. The set \(\beta c\le R_*^2\) has probability at least \(15/16\), and there \(\operatorname{Re}w\ge0\). Intersect with the test region and \(|f|\le2\) to retain probability at least \(3/16\). In coordinates \(x=\sqrt\beta\,\operatorname{Im}w/(1+\operatorname{Re}w)\), this set is inside \(|x|\le R_*\) and has Lebesgue volume at least an absolute constant. Indeed the p density against Haar is at most \(C\beta^{3/2}\) by mixing the single-link conditionals and the same ball estimate as in §3.

On the test region write \(f=P(x)/(1+|x|^2/\beta)^r\). The polynomial P has degree at most \(2r\) and magnitude at most \(2^{r+1}\) on the retained set. From a point of maximum magnitude in the ball take rays. By polar integration one ray meets the set in length at least \(c_0/R_*^2\), since distances are at most \(2R_*\). Choose \(2r+1\) points there separated by at least \(c_r/R_*^2\) by successively deleting short intervals. Univariate interpolation bounds the maximum by \(C_r R_*^{6r}\). This also bounds the coefficient norm up to \(C_r\) by restriction to the unit ball. Since \(\beta c=2|x|^2/(1+|x|^2/\beta)\), it follows globally that
\[
                 |f|\le C_r R_*^{6r}(1+\beta c)^r .
\]
Integrating the fourth power using \(p(\beta c>y)\le\min(1,B e^{-y/2})\) proves (9).

For \(q=\mathcal L(w\mid\mathcal C_j,u_j)\), put \(h^2=\int(\sqrt{dq}-\sqrt{dp})^2\), using any common dominating measure. Then \(h^2\le\min(2,D_{\rm KL}(q\Vert p))\) by Jensen on the affinity. Cauchy gives
\[
 |E_q f-E_p f|^2\le 2 h^2(E_q f^2+1).
\]
Average over the input. The expectation of \(h^4\) is at most \(2 I_j\), while the expectation of \((E_q f^2)^2\) is bounded by (9). Use Cauchy again. For each real component of \(A_j\) its pairing with f equals its pairing with \(E_q f-E_p f\). Take the supremum of the squared pairing over unit tests in the relevant subspace separately for each component and sum. This proves (8) without an additional dimension factor.

### 5. Stopping once for the whole input list

For each chord e stop at the first j at which \(D_j^*>B\) or \(I_j>\delta\). Write \(E_e\) for stopping before the input list ends, including the test just before the last input. Set \(E_e=\varnothing\) at tree positions. Doob's inequality for the nonnegative martingale in (7), SEED4 (6), Markov's inequality and the two chain rules give
\[
 \frac1n\sum_e\mathbb P(E_e)
   \le \frac{512}{B}+\frac{I(J;S\mid R)}{n\delta}
   \le p_*:=\frac{512}{B}+\frac{C}{\delta H_0^3}.                   \tag{10}
\]
For the last inequality take \(H_0\le d\) sufficiently large with
\(s\ge(10H_0^{10})^4,\ \beta\ge(10H_0^{10})^{80}\).
Indeed \(I(J;S\mid R)\le I(S;J)\le I(S;\partial_{j_Y-l+H_0})\), where \(j_Y=\lceil3s/4\rceil\). Use the raw-information part of SEED11 (3),(5) at this outward separation from S, with the translated facet geometry checked in SEED22 §7. The first inequality uses separation of R from S at J.

Restrict \(\mathbb P\) to the raw triple \((R,J,S)\) from here on. All the stopping events remain measurable. On this triple a single probability \(\nu\) is given by
\(\nu(F)=[|H|^2 1_F]/V\). The density \(D=d\nu/d\mathbb P\) averages the actual noise, labels and time with their specified weights. It is measurable in R,J after integrating the outer law by separation. At fixed e, the price from the stopping index through the end satisfies
\[
             \sum_j[1_{\{\text{stopped by }j\}}a_j]
                 \le [1_{E_e}|H|^2]=V\nu(E_e).                     \tag{11}
\]
On each event of first stopping at i, measurable before \(u_i\), the sum over \(j\ge i\) equals the integrated conditional variance of H given \(\mathcal C_i\) restricted to that event. This follows by orthogonality since the terminal input history determines H. Dropping the squared conditional mean and summing i proves (11).

For any \(K\ge1\), using (8) before stopping and the trivial bound afterwards proves
\[
 \boxed{\displaystyle
 \frac{1}{nV}\sum_{e,j} M^{\rm p}_{je}(r)
   \le C_r(1+\log B)^{8r}\sqrt\delta
                 + K p_*+\int(D-K)_+\,d\mathbb P.}                 \tag{12}
\]
The same estimate holds with the maximum in (8) inside the brackets at chord positions. One may replace the last two terms for \(p_*<1\) by
\((D_{\rm KL}(\nu\Vert\mathbb P)+\log2)/\log(1/p_*)\). Apply the binary entropy inequality to the stopping event on the product with a uniform output index. Thus for fixed r, \(B=H_0,\ \delta=H_0^{-1}\), and \(H_0\to\infty\), uniform integrability of the force density suffices for convergence to zero. Alternatively relative entropy \(o(\log H_0)\) suffices. These are conditions on the **single incoming** squared force, with no inverse powers of the individual incoming increments.

## Not done / not checked

**GAP:** No uniform integrability of D is proved here. Neither (4) nor (12) controls the operator norm of the normalized entries of SEED23b (12). Even with the stated tail assumption the latter mean bound has fixed degree, and the omitted spectrum and \(V/W_h\) remain separate. For \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) keep the same issued fits with cutoff first at fixed outer index and the prescribed outer returns thereafter. The other masks and the continuum gap remain open.

## Resume here

For a wider set of candidate fresh loops, check whether the ordinary conditional Wilson law with the already revealed pins gives a uniform prediction estimate before the force weighting. A bank of extra observations has to be distinguished from a complete separating surface.
