# YM-GLUE6v. Wilson separator priors and a joint first moment on the recurrent path

## Result

Keep the actual Wilson density of the separator conditional on its immediate exterior. The sharp local odds \(\bar q\) uniform over mixtures of these laws are obtained from mixtures of **two exterior configurations**, including the possible correlations within each configuration. The calculation retains the entire normalized free-source weight. Equation (7) is a computable upper bound from two local spectral quantities. Equations (8)–(10) prove a quantitative strict improvement over the arbitrary-separator odds \(q\) whenever \(q>0\).

For the GLUE6u path, one can use a single joint conditional first moment of two consecutive costs over **15 cells**. This uses actual pin supports after taking the martingale expectations. It works with either \(q\) or \(\bar q\). There is no claim that this first moment is below one at the benchmark, or that a bound on one path controls the tree.

## Labels

**Conjectured** pending independent paper review. Analytic finite-volume comparison. No measurements.

## Evidence

I used GLUE6j (8a32c425f) for the normalized kernel and martingale, GLUE6n (7de58dc1f) for weighted sums, GLUE6u (7159ab31f) for the path and the fractional packing extension (2251882d1) for the comparison with full read boxes.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
sed -n '30,111p' "$N/YM-GLUE6j-martingale-shells.md"
sed -n '31,57p' "$N/YM-GLUE6n-weighted-masks.md"
sed -n '29,70p' "$N/YM-GLUE6u-recurrent-mask.md"
git show 2251882d1 | tail -110
~~~

### 1. The boundary law that is really available

Use the positive periodic SU(2) Wilson law of GLUE6j. In the radius-one cell box \(B(C)\), freeze the old pins \(z\) of the mask \(M\), leaving the source \(X\), the hidden links \(I\), and the shell \(Y\) free. The outermost site layer belongs to the box. Its free links constitute \(Y\). Let \(e\) specify all exterior links in squares meeting a free link of the box. Only a one-site exterior layer can occur. Write
\[
 L_z(x,y)=e^{H_z(x)}K_z(x,y),\qquad
 Z_z(y)=\int L_z(x,y)\,dx,\qquad p_y(x)=L_z(x,y)/Z_z(y)
\]
with the definitions in GLUE6j (2). Let \(W_{z,e}(y)\) be the exponential of the remaining terms meeting the shell and meeting neither \(I\) nor \(X\). Conditioning on all exterior links gives the joint law
\[
    p_y(x)\,dx\,\nu_e(dy),\qquad
    \nu_e(dy)={Z_z(y)W_{z,e}(y)\,dy\over
                          \int Z_z(y')W_{z,e}(y')\,dy'}.            \tag{1}
\]
Haar products have mass one. No plaquette touching \(X\) or \(I\) crosses out of the box. This proves that the normalized channel \(p_y\) is the same for all \(e\). Remote fixed cells affect the conditional distribution of \(e\), and may fix some of its coordinates.

Given the whole previously revealed history \(P\), the true shell prior is \(\nu=\int \nu_e\,\alpha_P(de)\) with the **conditional** law of \(e\) given \(P\). In particular the mixing distribution includes the local partition function. We bound uniformly over all probability laws \(\alpha\) on \(e\). This enlarges the actually attainable family, but every component retains its Wilson weights. It uses no independence assumption between \(e\) and the shell.

### 2. A sharp two-exterior test

For any such prior let \(r(\nu)\) be the maximal correlation of \(X,Y\) in (1) with \(\nu\) in place of \(\nu_e\). Define
\[
 \bar q_M(z)=\sup_\alpha {r(\nu)^2\over1-r(\nu)^2}.
\]
Empty shells give zero. All densities at fixed mesh are positive continuous on compact spaces, with finite upper and positive lower bounds uniform over the indicated pins. Suppress \(M,z\) temporarily. For a real nonconstant source test \(f\in L^2(dx)\) write
\[
 m(y)=E_{p_y} f,\quad v(y)=\operatorname{Var}_{p_y}f,\quad
 m_e=E_{\nu_e}m,\quad a_e=\operatorname{Var}_{\nu_e}m,\quad
 v_e=E_{\nu_e}v .
\]
By adjunction and total variance the odds are the supremum over \(f\) of the ratio of explained to residual variance. For a fixed \(f\) and mixture the ratio is
\[
                   {E_\alpha a_e+\operatorname{Var}_\alpha m_e
                              \over E_\alpha v_e}.                \tag{2}
\]
Both terms of the numerator are needed.

For a proposed bound \(t\ge0\) put \(J_e(f)=t v_e-a_e\). Then \(\bar q\le t\) holds exactly when for every test
\[
 J_e(f)\ge0,\qquad
 |m_e-m_{e'}|\le\sqrt{J_e(f)}+\sqrt{J_{e'}(f)}
                         \quad\text{for all }e,e'.               \tag{3}
\]
Indeed a single exterior gives the first condition. On two exteriors with weights \(1-u,u\) the remaining inequality is
\[
            u(1-u)(m_e-m_{e'})^2
                   \le (1-u)J_e(f)+uJ_{e'}(f).                   \tag{4}
\]
Divide by \(u(1-u)\) and minimize in \(0<u<1\), taking limits when a square root vanishes. Conversely (3) says the intervals \(m_e\pm\sqrt{J_e(f)}\) meet pairwise. A common real point \(c_f\) then gives
\(\operatorname{Var}_\alpha m_e\le E_\alpha(m_e-c_f)^2\le E_\alpha J_e(f)\).
This proves (2) is at most \(t\). Hence taking only two exterior configurations and their mixture weight is sharp for the specified convex hull.

One may quotient constants by restricting to \(L^2_0(dx)\) with Haar mean zero. Here \(v(y)\ge(\inf p_y)\|f\|_2^2\) by minimizing over centers. Thus the ratio is uniformly continuous in the density data in uniform norm on the unit sphere of tests, by the integral expressions for its numerator and denominator. Taking the supremum over tests preserves that continuity. Maximizing over the compact pair and weight parameters gives a continuous local function of \(z\). It is gauge invariant by changing variables on all exposed and hidden links and transporting both exterior assignments together. These observations justify its use in place of \(q_M\) in GLUE6j (6)–(7), as well as the local moment and reflection arguments. In particular the choice of the pair is absorbed into a deterministic function of old pins before any path products are formed.

### 3. Finite operator and overlap bounds

Let \(\pi_e(x)=\int p_y(x)\nu_e(dy)\). For \(t\) strictly above all one-exterior odds the forms \(J_e\) define uniformly positive bounded operators on \(L^2_0(dx)\). Thus (4) for every test is the scalar bound
\[
    u(1-u)\left\langle d,\big[(1-u)J_e+uJ_{e'}\big]^{-1}d\right\rangle
                  \le1,\qquad d=\pi_e-\pi_{e'}.                  \tag{5}
\]
This follows by Cauchy in the indicated quadratic form with equality at its inverse applied to \(d\). At a singular endpoint use (3) directly. A finite truncation of the inverse alone can underestimate the required quantity.

A simpler sufficient bound uses the centered kernel
\[
  T_e(y,x)=\frac{p_y(x)}{\pi_e(x)}-1
       \quad\text{from }L^2(\pi_e\,dx)\text{ to }L^2(\nu_e).
\]
Its squared norm is the single-exterior squared maximal correlation. Choose a uniform upper bound \(\theta<1\) on these squared norms. For example a candidate for a fixed integer \(l\ge1\) is the supremum of \(\operatorname{Tr}[(T_e^*T_e)^l]^{1/l}\), with the root taken after the trace. For \(l=1\) this is the supremum of \(\int\nu_e(dy)\int(p_y-\pi_e)^2/\pi_e\,dx\). The kernels are Hilbert–Schmidt. These upper tests may exceed one. The exact norms satisfy \(\theta\le q/(1+q)\) when \(\theta\) denotes their supremum.

Define the overlap of the normalized exterior-to-source channel by
\[
 H_*=\min_{e,e',\,0\le u\le1}
         \int {\pi_e(x)\pi_{e'}(x)\over
                      (1-u)\pi_e(x)+u\pi_{e'}(x)}\,dx>0.           \tag{6}
\]
With the selected \(\theta\) one has
\[
                   \bar q\le {1\over(1-\theta)H_*}-1.             \tag{7}
\]
In fact \(v_e\ge(1-\theta)\operatorname{Var}_{\pi_e}f\), and the binary overlap theorem GLUE6j (3)–(4) applied to \(e\mapsto\pi_e\) gives \(E_\alpha\operatorname{Var}_{\pi_e}f\ge H_*\operatorname{Var}_{\int \pi_e\,d\alpha}f\). Combining the bounds proves (7). It separates the local fluctuation of the shell from information arriving through its far side. No reference to the absolute vacuum normalization is required.

### 4. Strict quantitative smoothing on the Wilson shell

Here is an independent upper estimate at every positive finite coupling. Write \(q\) for the GLUE6j arbitrary-prior odds at fixed \(z\). Suppose \(q>0\). Let \(\Delta\) be the log cross-ratio diameter of \(L_z\) and put
\[
 D(y,y_*)=\operatorname{osc}_{x}
               \log {L_z(x,y)\over L_z(x,y_*)}.
\]
Thus \(D\le\Delta\). For a nonconstant \(f\), the sharp arbitrary-prior bound gives a common center \(c\) of the intervals \(m(y)\pm\sqrt{q v(y)}\) by the same argument as (3), applied to point masses on the shell. Project \(c\) into the range of the means. This does not increase any distance. The shell is connected and the mean continuous, so \(m(y_*)=c\) for some \(y_*\).

Under \(p_y\), the likelihood ratio \(p_{y_*}/p_y\) has mean one and range ratio bounded by \(e^{D(y,y_*)}\). A variable of mean one in \([a,b]\) has variance at most \((b-1)(1-a)\). Maximizing with \(b/a\le e^D\) gives \(\sinh^2(D/2)\). Cauchy on the source therefore yields
\[
 (m(y)-c)^2\le v(y)\min\{q,\sinh^2[D(y,y_*)/2]\}.                 \tag{8}
\]
Moreover \(p_y/p_{y'}\ge e^{-\Delta}\), hence \(v(y)\ge e^{-\Delta}E_\nu v\) for any prior by the infimum representation of variance. Average (8) and use the nonnegative deficit on the full family (1). This proves
\[
 \bar q\le q-e^{-\Delta}\inf_{e,y_*}\int
           [q-\sinh^2(D(y,y_*)/2)]_+\,\nu_e(dy).                  \tag{9}
\]
The infimum is over a compact local family. The estimate remains true with any finite positive upper bound \(Q\ge q\) replacing both occurrences of \(q\) on the right, by taking the intervals for \(Q\).

For a fully explicit Wilson lower bound on the subtracted term, it suffices to keep the \(K\) shell links read by plaquettes touching \(I\), and \(d_j\) their respective numbers of such plaquettes. One may further restrict to links and terms in the source-connected hidden components of GLUE6n §5, deleting independent factors before differentiation. Varying link \(j\) by chord distance \(\delta_j\) changes its incident scalar parts by at most \(\delta_j\) each. Thus \(D\le2\beta\sum_j d_j\delta_j\). Take \(0<\delta_j\le2\) with
\(\beta\sum_j d_j\delta_j\le\operatorname{arsinh}\sqrt{Q/2}\).
The shell law (1) is a marginal of the local Wilson integral including every square touching a free link. Conditional on all other links before marginalization, each such link has field length at most \(6\beta\). The tower of single-link conditional cap bounds therefore gives
\[
 \bar q\le Q\left[1-\tfrac12 e^{-\Delta}
     \prod_{j=1}^K {e^{-6\beta}\over Z(6\beta)} C(\delta_j)\right]
                               <Q,                              \tag{10}
\]
where \(Z(r)=\int e^{r\operatorname{Re}U}dU\) and
\(C(\delta)=(\phi-\sin\phi\cos\phi)/\pi,\ \phi=2\arcsin(\delta/2)\).
Here the center \(y_*\) is fixed for the test and pin data, independently of the shell draw. The product uses a conditional lower bound for each event, with no assumption of independence. For no relevant links the channel is constant. For \(q=0\) both odds vanish. Taking \(Q=q>0\) proves strict improvement. The numerical saving in (10) can be extremely small.

For a concrete Wilson upper bound take the isolated \(Y=t-x\) cell of GLUE6l at width two (here \(Y\) denotes the cell). There are exactly four crossing squares between source and free buffer. Indeed to span both signed coordinate changes, two anchors of a square must differ by \(t-x\) at site level, leaving the two transverse coordinates free in \(\{0,1\}\). For each transverse choice the source temporal link couples to one distinct hidden \(x\)-link through two common pins at cell \(-x\). After the source-only factor is discarded from the cross ratio, the dependence consists of four linear terms \(\beta D_i\cdot X_i\) for unit quaternion coefficients \(D_i\) and hidden links \(X_i\), with pin rotations included in \(D_i\).

Interpolate the four coefficients affinely between the two source choices. At every interpolation parameter the conditional field on each \(X_i\) has length at most \(6\beta\), since the other five unit staples contribute at most \(5\beta\). The conditional mean therefore has norm at most \(A(6\beta)=(\log Z)'(6\beta)\), and so does its average. The derivative of the log integral has absolute value at most \(8\beta A(6\beta)\), by the four chord lengths at most two. Comparing two separator choices gives
\[
 \Delta\le16\beta A(6\beta),\qquad
 q\le Q=\sinh^2(4\beta A(6\beta))
\]
by GLUE6j (5). This supplies (10) without a measured input. The unaveraged upper bound is already far above one at \(11949/5000\), so this estimate does not verify the singleton threshold.

A two-input check distinguishes the two terms in (7). Let \(X,Y,e\) be signs, with \(E[X\mid Y]=rY\) and \(E[Y\mid e]=c e\), \(0<r,c<1\). In the balanced mixture the maximal correlation is \(r\), and the arbitrary-prior maximum also equals \(r\). At either fixed exterior the squared correlation is \(\theta=r^2(1-c^2)/(1-r^2c^2)\), while \(H_*=1-r^2c^2\). Equation (7) is exact. Dropping the between-exterior term would fail. This control has a disconnected shell, explaining why the connected-range step in (8) matters.

### 5. A joint first moment on fifteen cells

Take the GLUE6u recurrent path on its fitting tori and time-return prefixes. Use the notation of its §1, with centers \(P_i,C_i\), the third singleton axis \(t\) and
\[
 P_{i+1}=P_i-({\bf j}+t),\quad C_i=P_i-t,\quad
 S=\{0,-{\bf j},\text{six negative pairs, four negative triples},-u,-v\},
 \quad S'=S\cup\{-t\}.
\]
In the following sentence \(P_i\) denotes a center, not a pin sigma-field. The cost at \(C_i\) reads \(P_i+S\). The cost at \(P_{i+1}\) reads just
\[
 P_i+S_-,\qquad S_-=\{a\in S':a_t=-1\}.
\]
Indeed those eight cells have relative \(t\) coordinate 1 from \(P_{i+1}\) and remaining coordinates 0 or 1. The others have \(t\) coordinate 2. Earlier groups are outside the radius-one box by the GLUE6u wrap check. In detail groups \(k\ge2\) steps back in the pair index have relative special coordinates \(2k-1,2k\), at circular distance at least two for \(k=2,3\) with periods at least ten. For \(k\ge4\) the actual lifted time distance is at least \(k-1\) in the long-period regime.

Therefore the 15-cell groups \(G_i=P_i+S'\) contain all the old pins read by the pair of costs at \(C_i,P_{i+1}\). The groups are mutually disjoint. At pair-index separations one, two or three the special coordinates differ by \(2k-1\) to \(2k+1\), excluding coincidence even after wrap. At larger separation the actual time does the same. The statement refers to outgoing links by anchor. Whole radius-one boxes need not be disjoint, in agreement with the overlapping-box calculation in the fractional packing note.

Write \(Q_i\) for the product of the two costs at \(C_i,P_{i+1}\), choosing \(q\) or \(\bar q\) at each. These are functions only of the links in \(G_i\): maximizing over exteriors in \(\bar q\) leaves no exterior value as an argument. Define
\[
        B_*=\sup_i\sup_\omega E_\mu[Q_i\mid U_{G_i^c}=\omega].
                                                                    \tag{11}
\]
Equation (11) is a finite Wilson integral over just the 15 cells with the ordinary boundary action. There are no independent redraws of the two factors in this integral. Remove the last group by conditioning on its complement, on which all other factors are measurable. Repeat to obtain
\[
                       E_\mu\prod_{i=0}^{h-1}Q_i\le B_*^h .         \tag{12}
\]
The initial \(P_0\) cost has no pins, and either unpaired endpoint costs at most the fixed-mesh uniform constant. Thus \(B_*<1\) suffices for exponential decay of this one path contribution. It would not by itself pay for the branching of the full recursion. In contrast to a marginal first moment of a single cost, the group contains **both** factors sharing old links and the moment is conditional on its exterior.

### 6. Scope

For the entire tree the local \(\bar q\) can be used with the same conditional moment, weighted or reflected tests as \(q\). Given their hypotheses, one takes the full time return at fixed mesh, spatial volume and separation, then the large-separation limit. A rate with adequate slack in physical units and the intended volume and cutoff order still requires independent proof. The GLUE6u lower bound uses a different prior class and does not transfer automatically to \(\bar q\).

## Not done / not checked

**GAP:** no certified benchmark bound below the needed contraction thresholds for (7), (9) or (11). Strict finite smoothing need not be uniform in volume, coupling or width. No formal verification or experiment.

## Resume here

Audit the within-exterior term, the centering in (8), and the eight-cell overlap at \(P_{i+1}\). A tighter next test may replace independent worst-case evaluations of the two costs in (11) by one matched Wilson calculation retaining the common pin distribution.
