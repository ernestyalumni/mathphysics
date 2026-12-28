# YM-SEED5. A bounded Wilson score test and the cost of discarding its cancellation

## Result

For the empty mask, SEED4's intermediate integral has an upper bound using **one ordinary Wilson field** with independent heat on its inner skin. Compare the force conditional on the noisy skin and the outer reading with the force conditional on the entire noisy skin alone. The weight in (4) is bounded by \(16/27\). Over all heat times this test costs at most four times the exact binary loss. In particular a rare large likelihood ratio need not be priced by its logarithm.

There is an obstruction to replacing the second force by a local fit and charging the resulting square in full. Even with the exact pair weights in (2), the integrated diagonal cost has lower limit at least \(1-2\cdot10^{-6}\) in the simultaneous range (14). This includes growing fit radii. If the desired binary cost actually stays small, the diagonal cost diverges in this range. A family of disjoint noisy rectangles detects the missing common force. The exact signed subtraction removes it.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for the prior results identified below. No measurement, numerical test or Lean run. The original middle estimate is open.

## Evidence and scope

SEED2 supplies the deterministic order, SEED3 the alternative swap budget. Use SEED4 at 87a1416d0 with the Haar-ball clarification 51ce10b78. R181 already uses triangular discrimination and a binary posterior. R552cl and PAIR1i treat other conditional score integrals. R267 proves a fixed-radius obstruction for an undiffused slice by a local Gaussian limit. R269 distinguishes that slice score from the force change on observing a distant slice. Here the observation is a cubical skin with **positive** heat and the error retains the pair likelihood weights. The proof uses only the ordinary Wilson law, site reflection and group heat.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 87a1416d0:"$N/YM-SEED4-first-mask.md" | grep '^### '
git show 87a1416d0:"$N/YM-PAIR1i-posterior-exposure.md" | head -10
git show 87a1416d0:"$N/YM-R267-local-limit.md" | head -14
git show 87a1416d0:"$N/YM-R269-mirror-limit.md" | head -12
~~~

### 1. The pair denominator

Work on the ordinary periodic \(4s\times(8s)^3\) lattice, \(s\ge8\), with probability Haar links and weight proportional to
\(\exp[-\beta\sum_f(1-\operatorname{ReTr}U_f/2)]\).
Use the first cell \(Q=[0,s-1]^4\) up to translation and the one-anchor skins of the boxes \([-k,s-1+k]^4\), with all outgoing positive links. Take inner skin X at \(0\le i\le\lfloor s/4\rfloor\) and outer skin Y at \(\lceil3s/4\rceil\le j\le s\). There are no earlier neighbor pins. Diffuse X by independent round \(\Delta/2\) heat for time u to Z. In this section fix i,j,u.

Write \(\nu\) for the true Y marginal, \(p_y,p\) for the conditional and marginal Z densities against probability Haar, and
\[
 t_y=p_y/p,\qquad a_y=\nabla\log p_y,\qquad a=\nabla\log p.
\]
The scores are respectively the conditional means of the original Wilson force given \((Z,Y)\) and Z by SEED4 (5). In particular \(a=E[a_Y\mid Z]\). At fixed z integrate y and \(y'\) independently under \(\nu\), writing \(t=t_y,\ b=t_{y'}\). Thus \(\int t\,d\nu=1\). Denote the product expectation with z of density p by \(E_0\), and ordinary joint expectation on \((Z,Y)\) by E, so \(E f=E_0[t f]\) for functions of these two arguments.

The fair alternative in SEED4 evaluates the gradient of \((t-b)/(t+b)\) with density multiplier \((t+b)/2\). Thus exactly
\[
 \begin{split}
 1-G_u &= E_0[2tb/(t+b)],\\
 {\cal E}_{ij}(u)&=E_0\,k(t,b)\,\|a_y-a_{y'}\|^2,\qquad
 k(t,b)=\frac{2t^2 b^2}{(t+b)^3}.
 \end{split}                                                        \tag{1}
\]
For any common vector \(c=c(z)\), put
\[
 w_0(z,t)=\frac{2}{t}\int k(t,t_{y'})\,d\nu(y'),\qquad
 D_c(u)=E\,w_0(Z,t_Y)\|a_Y-c\|^2 .
\]
As \(k=\int_0^\infty l^2 t^2 b^2 e^{-l(t+b)}\,dl\), expansion gives
\[
 {\cal E}_{ij}(u)=D_c(u)-
 2\int p(z)\,dz\int_0^\infty l^2
  \left\|\int t_y^2 e^{-l t_y}(a_y-c)\,d\nu(y)\right\|^2 dl .        \tag{2}
\]
Use square-integrable fits, or take the upper bound as vacuous when the diagonal is infinite. At fixed regulator all densities are positive and smooth on compact spaces. The diagonal here uses the exact kernel including the third power of the pair denominator. One cannot charge it as though the second term vanished.

The total weight obeys
\[
 E\,w_0=2E_0 k\ \ge\ (1-G_u)^2/2 .                                 \tag{3}
\]
Indeed \((2tb/(t+b))^2=2k(t,b)(t+b)\) and \(E_0(t+b)=2\). This lower bound will let us use concentration under the original law even when the weights depend on every observed link.

### 2. A single-field sufficient test

One can use
\[
 w_0(z,t)\le w(t)=
 \begin{cases}
 16/27 & 0<t\le1/2,\\
 4t/(1+t)^3 & 1/2\le t\le2,\\
 16/(27t) & 2\le t .
 \end{cases}                                                       \tag{4}
\]
For \(x=b/t\), \(k(t,b)/t=2x^2/(1+x)^3\). A concave majorant replaces this function on \([0,1/2]\) by \(8x/27\) and on \([2,\infty)\) by \(8/27\). The ratio to x peaks at \(1/2\), the function peaks at 2, and its second derivative has sign \(1-4x+x^2\) in between. The joins are tangent. Jensen at \(E_\nu x=1/t\) proves (4).

With the **full** score a, put \(J(u)=E\,w(t_Y)\|a_Y-a\|^2\). We have
\[
 {\cal E}_{ij}(u)\le D_a(u)\le J(u),\qquad
 G_v\le\int_v^\infty J(u)\,du\le4G_v \quad(v\ge0).                  \tag{5}
\]
In fact choose \(f(1)=f'(1)=0,\ f''(t)=2w(t)/t\). Differentiating \(\int p f(p_y/p)\) with both densities following heat gives minus \(\frac12\int p f''(t_y)|\nabla t_y|^2\) by integration by parts. Integrating over y and time gives the middle integral as \(E_0 f(t)\) at v, since the densities approach one. For \(h(t)=(1+t)/2-\sqrt t\), \(f''\le4h''=t^{-3/2}\) by (4) and \(1+t\ge2\sqrt t\). Hence \(f\le4h\). For each y the affinity with p dominates the mean affinity with \(p_{y'}\) by concavity of square root. The mean loss with \(p_{y'}\) is at most \(G_v\) by SEED4 §1. This proves the upper bound. The lower one follows from (2) and SEED4 (4). The factor four compares **tails**, with no claim of a reverse comparison on an arbitrary subinterval.

Consequently the following ordinary first moment suffices for SEED4 (10), with the times and the averaging over i,j specified there. We require
\[
 E_{i,j}\int_{u_0}^{U} J(u)\,du
       \le 2\epsilon-\epsilon^2-2\eta,\qquad
 \epsilon=1/150000,\quad\eta=10^{-6}.                              \tag{6}
\]
The stronger SEED3 version uses \(\epsilon/2-2\eta\). The true likelihood and the conditional means enter this formula. A single-field expectation need not be cheap to evaluate.

### 3. A rectangle missed by each local fit

Now allow a separate real fit for each component of c using only noisy X links with anchors at max distance at most R from that component's anchor. Parameters, the component, i,j,u and the law may all be known. No value of Y is used. We lower-bound even \(D_c\), which allows more favorable weights than (4).

Take a dyadic integer \(r\ge R+2\), \(s\ge16r\). Work on one flat face of X, away from its edges, with tangent axes 1,2,3. At a center o take the marked link e from o in direction 1 and one unit left derivative \(L_e\). In coordinates relative to o use the rectangle with base from \(-r e_1\) to \(r e_1\) through e, and height \(r e_2\). The base has length \(2r\), the detour back has length \(4r\). Let B include every X edge with both endpoints in the max ball of radius \(r-1\), plus the two end stubs of the base. It contains the allowed input, including normal links. Its only vertices on the detour are the two base endpoints and \(|B|\le4(2r-1)^3+2\le33r^3\). Each anchor in the ball lies on the selected face if it belongs to the skin. All detour edges, taken in their positive orientation when stored, belong to X.

Choose \(N\ge(s/(8r))^3\) centers with disjoint vertex sets for these constructions. For example divide each tangent side into consecutive groups of \(4r\) anchors, discard the remainder and take offset \(2r\) in each full group. Normal links extend at most one step. Only the marked scalar component at each center will be used.

Let \(\phi\) be the real trace divided by two around the rectangle, \(h_e=L_e\phi\) on the observation. Then \(|h_e|\le1,\ L_e h_e=-\phi\). Write \(W_e\) for the same normalized trace on the original field. The unconditional rectangle estimate used below is
\[
                   E(1-W_e)\le26 r^2/\beta\qquad(\beta\ge26).       \tag{7}
\]
Indeed SEED4 (6) and Jensen give \(E P_f\le 2\log(512)/\beta\le13/\beta\). Doubling either side of a rectangle gives a mean trace at least the square of the original mean. To see this, cut through the middle of the doubled side and the opposite site plane. Condition on all links tangent to those planes in them. The two halves are independent with reflected laws by the plaquette decomposition. An open three-side path between the cut endpoints in one half and the reflected path in the other have normalized trace pairing equal to their quaternion dot product. Its conditional mean is the squared norm of the conditional path mean. Pairing that mean instead with the unit straight transporter on the cut gives the smaller rectangle. Cauchy–Schwarz after averaging proves the assertion. The even periods fit the cuts, with the paths strictly short of the second plane. Dyadic doubling gives \(E W_e\ge(1-13/\beta)^{2r^2}\), proving (7). No estimate at a prescribed exterior pin was used.

### 4. How much of the loop a bounded local function can see

Write \(q=e^{-3u/2}\) in this section, **without** the factor 1024 used in SEED4. Use the heat window
\[
 v_r=\tfrac23\log(2^{16}r^3),\qquad v_r\le u\le v_r+1,\qquad
 q_-=e^{-3/2}2^{-16}r^{-3}\le q\le 2^{-16}r^{-3}.                  \tag{8}
\]
Condition first on the original field x. Apply independent Haar gauges to all vertices of X, leaving Y untouched, then apply the heat. This procedure has exactly the original joint law of \((Z,Y)\) **after** averaging x, by gauge invariance and the disjoint vertex sets. Write \(E_x\) for expectation over those new gauges and heat at fixed x. The clean loop \(W_e(x)\) is unchanged by the gauges.

The unit-link heat density K satisfies \(|K-1|, |L_e K|\le8q\) by SEED4 §4. The scalar heat score \(S_e\), derivative in the observed variable of the log heat density at the gauged input, is bounded by \(16q\). Its conditional mean given Z,Y is the corresponding component \(a_{Y,e}\) by differentiating the mixture. Clip each marked fit \(c_e\) to \([-16q,16q]\). This can only reduce the diagonal loss. Integration by parts in the marked observation and the fundamental heat eigenvalue on each of the \(6r\) distinct links give
\[
 E_x[h_e S_e]=E_x\phi(Z)=q^{6r}W_e(x).
\]
We claim the competing local term satisfies, uniformly in the original field,
\[
                  |E_x[h_e c_e(Z_B)]|\le256q^{6r+1}.               \tag{9}
\]

First integrate the detour heat. The factor is \(q^{4r}\) by multilinearity, including for inverted links. The clean detour product retains only its two endpoint gauges. The remaining differentiated trace has magnitude at most one and reverses sign under a center flip of just one endpoint gauge at fixed observed base. Integrate the B observations against probability Haar after expanding their conditional heat density as a product of \(1+(K-1)\). In any term the selected B edges must connect the two endpoints. Otherwise flip the signs of all vertex gauges in the selected component of the first endpoint. This preserves every selected factor and negates the remaining trace. The fit is a function of the observations, held fixed during this integration.

In a connecting term designate a simple path of length k from the first endpoint to the second. Let m be the number of other selected edges. Integrate all internal path gauges except those incident to these m edges. There are at most \(2m+1\) path segments. On a segment of length d the integrated product of the centered heat factors is bounded by \(8q^d\). In fact the gauges along this simple path can be changed individually to absorb the successive clean and observed transporters, leaving a convolution of d copies of \(K-1\) with fixed end arguments. Explicitly, oriented factors are central functions of \(z_i^{-1}g_{i-1}x_i g_i^{-1}\), using inverses of both links on reverse traversal. Change \(g_i\) to \((z_1\cdots z_i)g_i(x_1\cdots x_i)^{-1}\) in the sense of using these products as the new variables. Consecutive new variables paired by inversion give conjugates of the old arguments. The convolution is the heat density at time \(d\,u\) minus one by the semigroup property and Haar normalization. The bound follows from the same heat expansion. Endpoint gauges and gauges touching extra factors may stay fixed throughout.

The product is therefore bounded after these integrations by \(8 q^k (512q)^m\). Summing extra choices costs at most \(\exp(512q|B|)\) after extracting \(8q^k\). A length \(2r+h\) path has at least \(2r\) steps in the positive first direction. Mark that many, then bound the h other choices by \(8^h\). The sum of \(q^k\) over paths is at most \(q^{2r}(1-8q)^{-2r-1}\) by the binomial series. Counting a selected set more than once in this absolute bound is harmless. Finally
\[
 e^{512q|B|}(1-8q)^{-2r-1}
 \le \exp(512q\cdot33r^3+16q(2r+1))<2 .
\]
Multiplying by \(q^{4r}\), 8 and the clip \(16q\) proves (9). The path integration is important here. Paying a fixed prefactor on **each** edge of the shortest path would change the range of fit radii.

### 5. Concentration before and after conditioning

Use the marked components only and set
\[
 T=N^{-1}\sum_e h_e(S_e-c_e),\qquad
 H=E[T\mid Z,Y]=N^{-1}\sum_e h_e(a_{Y,e}-c_e),\qquad
 d=q^{6r}.
\]
Conditionally on the full clean field x, the terms in T are independent because the new gauges and heat variables used in the patches are disjoint. Each is bounded by \(32q\). Thus
\[
 E_x |T-E_xT|\le32q/\sqrt N,\qquad
 E_xT\ge d\left(N^{-1}\sum_e W_e(x)-256q\right).
\]
There is no independence claim about the clean rectangles or the scores after posterior averaging. Since \(256q\le1/2\), convexity of the shortfall, (7) and the true unconditional law imply
\[
 E(1/2-H/d)_+\le E(1/2-T/d)_+
 \le \frac{26 r^2}{\beta}+\frac{32 q_-^{1-6r}}{\sqrt N}
 =:\delta .                                                        \tag{10}
\]
This uses the projection onto **all** of Z,Y in the genuine gauged experiment. A high-probability assertion at every fixed Y would require additional work.

For the clipped fits, \(\|a_Y-c\|^2\ge N H^2\) pointwise by Cauchy–Schwarz. Also \(H^2/d^2\ge1/4-(1/2-H/d)_+\) by the tangent to the square at \(1/2\). Equations (3), (4) and (10) now imply, also for the original fits,
\[
 D_c(u)\ \ge\ N q_-^{12r}
              \left[\frac{(1-G_u)^2}{8}-\delta\right]_+.           \tag{11}
\]
Using the original pair denominator matters twice. It makes the discarded term in (2) nonnegative and it gives (3). A small unweighted probability of failure alone would give no conclusion for arbitrary unbounded weights.

### 6. Simultaneous scales and the original test

Use SEED4 §6 exactly, with \(n_*=108s^3\),
\[
 u_0=\frac{\eta}{18\beta n_*},\qquad
 U=\max\left(\tfrac{26}3\log2,\
 \tfrac{126\log2+\log(n_*/(\eta\beta^2))}{12}\right).
\]
For \(r\ge2\) dyadic, \(s\ge16r,\ \beta\ge26,\ R\le r-2\), require \(U\ge v_r+1\). A sufficient simultaneous condition is \(\beta r^{12}\le s^{3/2}\), since \(108/\eta>4 e^{12}\). The entire unit window (8) lies inside the middle. If that condition on U is unavailable one can extend the test to \(\max(U,v_r+1)\) with the same high-tail guarantee. The obstruction for an extended test alone would say nothing about a shorter time interval.

Average with any fixed distribution on the allowed i,j at each regulator. Choose the same N across faces, for example \(\lfloor s/(4r)\rfloor^3\). Define
\[
 D=\mathbb E_{i,j}\int_{u_0}^U D_c(u)\,du,\qquad A=Nq_-^{12r}.
\]
Write \(B_{\rm mid}\) for SEED4's exact integral. Then \(B_{\rm mid}\le D\) by (2). For each u in (8),
\(E_{i,j}G_u\le B_{\rm mid}+2\eta\) by the two SEED4 tails and monotonicity. Averaging (11) by Jensen and integrating over that unit window gives
\[
 D\ge A\left[\frac{(1-B_{\rm mid}-2\eta)_+^2}{8}-\delta\right]_+ . \tag{12}
\]
In particular
\[
                   D\ge1-2\eta-\sqrt{8(\delta+1/A)} .             \tag{13}
\]
For \(D\ge1\) this is immediate. Otherwise use \(B_{\rm mid}\le D<1\) in (12). These inequalities hold for the exact diagonal even if the local fits vary separately at every link and time.

For instance take
\[
 \begin{gathered}
 s\longrightarrow\infty,\quad r\ge R+2\text{ dyadic},\quad
 r\log(2r)=o(\log s),\\
 r^2=o(\beta),\qquad U\ge v_r+1 .
 \end{gathered}                                                     \tag{14}
\]
Here \(A\to\infty\) since \(\log A\ge3\log s-O(r\log(2r))\), and \(\delta\to0\) since its second term is \(32 q_-/\sqrt A\). Equation (13) excludes the small diagonal budget. Equation (12) forces divergence if the original middle estimate succeeds. This applies also to the larger charge with w in (4) and the same local fits. A fixed R is allowed with fixed r when the displayed conditions hold. No running law for the bare coupling is inferred from these scales.

## Not done / not checked

**GAP:** The full posterior difference in (6) and the smaller exact binary integral still lack the required small upper bound. The witness detects a force common to the alternatives. It gives no lower bound on the original binary cost and no spectral conclusion. The argument permits nonlocal fits, corrections to a local diagonal and direct bounds on the signed difference. It does not test any of the seven masks with shared pins.

For the physical application take \(s=\lceil L/a_{\rm mesh}\rceil\) at fixed L, with \(s=LM\) exactly for the integer-length SEED2 invocation. The field on the auxiliary torus must use the actual issued coupling at that cutoff and outer index. Success of (6) must be combined with the other costs on the same indices. Frequency in the returned outer volume with eventual inner-cutoff success there suffices, subject to SEED2's matching, reconstruction, parity and divergence assumptions. The finite statements here exchange no limits and supply no such joint success.

## Resume here

Keep the shared part of the force through the last subtraction. In (2) the second term is an explicit squared conditional mean in a Laplace mixture. A candidate approximation should bound the *difference* between the two terms or project out a common nonlocal field before taking squares. The first check is whether it cancels the disjoint rectangle signal in §5 at its full summed cost.
