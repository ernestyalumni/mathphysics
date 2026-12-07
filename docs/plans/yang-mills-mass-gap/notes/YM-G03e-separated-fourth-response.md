# YM-G03e. The first separated response of the original-frame Wilson source

## Result

Let two deterministic face-source arrays $b,d$ have distinct base vertices $v,w$ on a finite SU(2) Wilson lattice. The first mixed derivative that can survive independent gauge rotations at the two bases has two derivatives at each. In the original unsourced measure,
$$
 \left.\partial_s^2\partial_t^2\log Z(sb_v,td_w)\right|_0
 =\operatorname{Cov}\bigl(O_v(b),O_w(d)\bigr),
$$
where, writing $x_p=\tau(P_p)$ and $y_p=\operatorname{Im}P_p$,
$$
 O_v(b)=-\beta\sum_{p:\operatorname{base}(p)=v}x_p|b_p|^2+
 \frac{\beta^2}{3}\sum_{p,q:\operatorname{base}(p)=\operatorname{base}(q)=v}
       (b_p\cdot b_q)(y_p\cdot y_q).
$$
The double sum counts ordered pairs. For one unit color on one face this reads $O_p=-\beta x_p+\beta^2(1-x_p^2)/3$. A vertex-local normalization of the logarithm can change the entire Hessian and leaves this separated derivative unchanged. For temporal faces the same coefficient is a physical electric-Casimir correlation on the exact transfer. At $0<\beta<0.168312837$ an axial cylinder comparison gives actual volume-uniform exponential decay in the four-dimensional periodic Wilson measure. On the two-dimensional periodic SU(2) Wilson lattice the response is positive and dominates $\beta^2$ times the connected plaquette correlation. In four dimensions the analogous comparison holds to leading order on the opposite faces of an elementary cube at strong bare coupling. A general nonzero-time spectral comparison does not follow from positivity and monotonicity alone.

**Conjectured** under the program convention for the paper derivations pending independent review. **Reproduced** for the finite orbit and compact Wilson sector controls in the evidence directory.

## 1. Independent base rotations

A gauge rotation at a base conjugates every face word there, hence rotates all its $y_p$ by the same $R\in SO(3)$. The normalized local Boltzmann insertion, averaged over that rotation, is
$$
 B_v(s)=\int dR\ \exp\left\{\beta\sum_{p:v}
 \left[x_p(\cos(s|b_p|)-1)-
    (R y_p\cdot\widehat b_p)\sin(s|b_p|)\right]\right\}.
$$
Terms with $b_p=0$ are zero. The original unsourced measure is gauge invariant. Product Haar on the vertex rotations gives $Z(s,t)/Z(0,0)=\mathbb E[B_v(s)B_w(t)]$ at distinct bases even if the two face sets share links. Haar first moments give $B_v'(0)=0$ identically for every configuration. Second moments $\int (R y\cdot b)(R z\cdot c)dR=(y\cdot z)(b\cdot c)/3$ give $B_v''(0)=O_v(b)$. Applying the logarithm proves the formula, including the product of means subtraction. Mixed derivatives with exactly one derivative at either base vanish identically at that base angle zero. For Taylor *coefficients* of $s^2t^2$ divide the displayed mixed derivative by four.

For a single face and $|b|=1$ the orbital integral is
$$
 B_p(s)=e^{\beta x_p(\cos s-1)}
        \frac{\sinh(\beta\sqrt{1-x_p^2}\sin s)}
             {\beta\sqrt{1-x_p^2}\sin s},
$$
with the continuous value at zero. Also $O_p=e^{-\beta x_p}\Delta e^{\beta x_p}/3$, where $\Delta\chi_d=-(d^2-1)\chi_d$ for a dimension-$d$ SU(2) character. This explicitly identifies the invariant measured by the quadratic insertion. With the physical plaquette action $q_p=1-x_p$, $O_p+\beta=(\beta+2\beta^2/3)q_p-(\beta^2/3)q_p^2$.

If $H_v$ is any original-frame local Hessian block, the scalar factor $\exp[-\tfrac12\sum_v H_v(\operatorname{Im}h,\operatorname{Im}h)]$ cancels this Hessian when $H_v$ is the actual block of $\log Z$. Here $h_p$ is the group-valued face source. This local factor equals one at every configuration of center-valued sources $h_p=\pm1$. Its coefficients can depend on the box and coupling. Any additive vertex-local term in $\log Z$ has zero two-base mixed derivative. Cancellation of the Hessian by this device therefore supplies no identity at general source backgrounds and no estimate on the covariance above.

## 2. Electric transfer and a fully four-dimensional short-distance check

Mark two standard temporal faces whose bases are distinct. Class averaging the insertion $h$ at a face replaces the plain kinetic eigenvalue on its spatial link by that value times $\chi_d(h)/d$. Indeed the convolution is central after averaging, and Schur's lemma gives the normalized character on each link representation. In the physical midpoint transfer $A=K^{1/2}W^2K^{1/2}$ its second derivative therefore inserts $-C_e$, where $C_e$ acts by $C_d=(d^2-1)/3$. For temporal distance $n$ on a box of time length $N$, the joint moment is
$$
 \mathbb E[O_p O_q]
 =\frac{\operatorname{Tr}(P A^{N-n} C_e A^n C_f)}
        {\operatorname{Tr}(P A^N)} .
$$
Subtract the product of corresponding one-point moments to obtain the connected response. At $n=0$ this formula is for two distinct-base faces, hence two distinct spatial edges. A repeated face would carry additional contact terms. The original, unnormalized Wilson single-link coefficient is $z_d=2I_d(\beta)/\beta$. Differentiating only a marked face's bare coupling instead inserts $u_d=\partial_\beta\log z_d$ and gives the corresponding connected correlation of $\tau(P_p),\tau(P_q)$. The trivial coefficient's logarithmic derivative must be included when writing the one-point formula with normalized $K$.

For $0<n<N$, $e=f$, and any self-adjoint diagonal physical insertion $D=C_e$ or the edge multiplier with entries $u_d$, these autocorrelations are nonnegative. In an eigenbasis of the positive physical transfer the diagonal terms, after centering $D$, are weighted squares; the off-diagonal terms have positive weights $\lambda_i^{N-n}\lambda_j^n$. Factorial kinetic decay makes the inserted traces finite. The corresponding mixed-observable correlation and arbitrary relative spatial positions do not acquire a sign from this argument.

For an actual four-dimensional local comparison consider standard parallel faces $p=(01,x)$ and $q=(01,x+\hat2)$ on an isotropic periodic torus of $L\ge3$. The six-face classification and Haar contraction of YM-G03c, section 3 at commit `d3362d6`, apply to the multivariate analytic expansion in the separate plaquette couplings. Exactly one elementary cube has both these opposite faces. Its fundamental character surface contributes $2^{-10}\prod_{f\in\partial c}\beta_f$. A group source at each of the two separate base vertices multiplies this term by $\cos s\cos t$. No smaller nontrivial surface reaches both faces. The uncoupled trivial plaquette factors have no connected mixed derivative. After setting the couplings equal,
$$
 \operatorname{Cov}(O_p,O_q)=\beta^6/1024+O_L(\beta^7),\quad
 \operatorname{Cov}(x_p,x_q)=\beta^4/1024+O_L(\beta^5),\quad
 \operatorname{Cov}(O_p,x_q)=-\beta^5/1024+O_L(\beta^6).
$$
If no elementary cube contains both distinct faces, the respective leading coefficients vanish. The separate closed-cube surface has the genus-zero partition $\sum_d d^2 z_d^6$. Its fundamental weight $4(\beta/4)^6=\beta^6/1024$ independently checks the coefficient. These are fixed-volume strong-coupling coefficients and do not give a growing-distance estimate.

## 3. Exact periodic two-dimensional Wilson comparison

Let the two-dimensional torus have $A$ faces. Repeated Haar convolution fuses the face representations to a single label $d\ge1$. Integrating the last commutator uses $\int\chi_d([U,V])\,dU\,dV=1/d$ by matrix coefficient orthogonality. Thus the partition sum with possibly unequal positive couplings is $\sum_d\prod_p z_d(\beta_p)$. Define $\pi_d=z_d(\beta)^A/\sum_j z_j(\beta)^A$ at common coupling. Distinct independently based group sources multiply each term by the two normalized characters. Individual coupling derivatives instead give $u_d$. The connected quantities are exactly
$$
 \operatorname{Cov}(O_p,O_q)=\operatorname{Var}_\pi C,\qquad
 \operatorname{Cov}(x_p,x_q)=\operatorname{Var}_\pi u,\qquad
 \operatorname{Cov}(O_p,x_q)=-\operatorname{Cov}_\pi(C,u).
$$
These depend on the total area and coupling, and are independent of the separation on the fixed torus.

For $R_d=I_{d+1}/I_d$ the derivative identity for $I_d$ gives $u_d=(d-1)/\beta+R_d$ and $u_{d+1}-u_d=(\log R_d)'$. The positive weight $e^{\beta x}(1-x^2)^{d-1/2}$ on $[-1,1]$ has mean $R_d$, by the integral representation of $\beta^{-d}I_d$. Its variance is positive, so $R'_d>0$. Folding about zero represents $R_d$ as the mean of the increasing function $x\tanh(\beta x)$ under the weight $\cosh(\beta x)(1-x^2)^{d-1/2}$ on $[0,1]$. Passing to $d+1$ reweights by the decreasing function $1-x^2$, so $R_{d+1}\le R_d$ by the two-copy covariance identity. It follows that
$$
 0<u_{d+1}-u_d\le 1/\beta\le (C_{d+1}-C_d)/\beta .
$$
All $\pi_d$ are positive. Using $\operatorname{Var}f=\tfrac12\mathbb E(f(D)-f(D'))^2$ with independent labels proves
$$
 \operatorname{Cov}(O_p,O_q)\ge\beta^2\operatorname{Cov}(x_p,x_q)>0,\qquad
 -\operatorname{Cov}(O_p,x_q)\ge\beta\operatorname{Cov}(x_p,x_q).
$$
For fixed $\beta$ and increasing $A$, $z_2/z_1=r=I_2/I_1\in(0,1)$, and all higher ratios are strictly smaller by the positive Bessel integral $0<R_d<1$. The factorial tail bounds their polynomially weighted contribution by $O_\beta((z_3/z_1)^{A-1})$. Hence $\operatorname{Var}_\pi C\sim r^A$, $\operatorname{Var}_\pi u\sim (u_2-u_1)^2 r^A$, and their ratio tends to $(u_2-u_1)^{-2}$. The strictly positive finite-volume covariance here is a common electric-label effect on a periodic surface.

## 4. A positive transfer that prevents an abstract decay comparison

Consider a three-state reversible stochastic matrix $T=P_1+\tfrac1{10}P_v+\tfrac1{100}P_w$, where $P_1$ projects onto constants, $P_v$ onto $v=(5,-8,3)$, and $P_w$ onto the remaining line. It is positive definite with strictly positive matrix entries and has uniform equilibrium. With the Wilson functions at $\beta=1$ on labels $d=1,2,3$, one has $C=(0,1,8/3)$ and $v\cdot C=0$, whereas $v\cdot u$ is strictly negative (between $-1.735073$ and $-1.735072$) by the positive-series Bessel certificate in the evidence. For each centered scalar $f$, its time-$n$ equilibrium autocorrelation equals
$$
 \tfrac13\left[(1/10)^n\|P_v f\|^2+(1/100)^n\|P_w f\|^2\right].
$$
The electric Casimir therefore decays at $(1/100)^n$ while the plaquette derivative has a nonzero contribution at $(1/10)^n$. This finite transfer is a control for inference from spectral positivity and the ordered functions alone. It is not a Wilson transfer. An additional Wilson-specific overlap or comparison estimate would be needed to transfer a separated fourth-response decay rate to a plaquette decay rate in four dimensions. Decay in one scalar observable would also leave other sectors to control.

## 5. A four-dimensional uniform decay regime at fixed strong bare coupling

Use the cylinder comparison at mathphysics commit `ddee775`, §3 and §5 of `notes/YM-R96-temporal-gauge-cylinder.md`. On a periodic spatial cube $L\ge4$ and $0<\beta<0.168312837$, put
$$
 k=\frac{4\beta}{3\pi}-\frac{3533\,\beta^3}{3\cdot10^6}.
$$
Choose $\theta>1$ with $12k+k(\theta+\theta^{-1})\le1$. The cited pin supplies this choice and bounds the physical subleading-to-leading transfer ratio by $\theta^{-1}$.

The unbounded edge multiplier $C_e$ need not have bounded operator norm. For the same temporal face use the original bounded Wilson-slab observable $O_p$. The function $-\beta x+\beta^2(1-x^2)/3$ decreases on $[-1,1]$ for this range of $\beta$, so $\|O_p\|_\infty=\beta$. For a bounded real slab function $F$, the kernel $D_F$ with the temporal links integrated obeys $|D_F(U,V)|\le\|F\|_\infty T(U,V)$ for the positive ordinary physical transfer kernel $T$. The pointwise estimate $|D_F f|\le\|F\|_\infty T|f|$ yields $\|D_F\|\le\|F\|_\infty\lambda_0$. In the infinite-time ground-state cylinder, insert $I-P_{\Omega}$ between $D_F,D_G$. With $n-1$ intervening transfers this gives
$$
 |\operatorname{Cov}_\Omega(F_0,G_n)|\le\|F\|_\infty\|G\|_\infty\theta^{-(n-1)}\qquad(n\ge1).
$$
The temporal-slab kernel and the midpoint generator are distinct representations of the insertion. A bound on the subleading eigenvalue alone does not bound the number of thermal states in a finite trace.

For the actual periodic trace of period $N\ge4$, the strip estimate removes that issue. Place the temporal-gauge seam in the slab containing $G$, between times 0 and 1. Condition on the seam's vector of vertex holonomies and its two spatial boundary slices. This fixes $G$, including its temporal plaquettes. The original gauge-invariant $F=O_v(b)$ has the same value after temporal gauge fixing. On the complementary strip from 1 to $N$ the conditional measure is precisely the unsourced auxiliary cylinder law used in R96, with the two pinned boundaries. The seam factors are constant under this conditioning. The integral over those endpoints and holonomies is still the original Wilson thermal measure.

Suppose $F$ lies in the slab from $n$ to $n+1$ for $1\le n\le N-1$. Write $\operatorname{osc}_i F$ for the maximum change of $F$ on replacing auxiliary spatial link $i$. Under two different boundary values, R96's coupled single-site estimate bounds the difference of conditional expectations by
$$
 \Big(\sum_i\operatorname{osc}_i F\Big)
 \left[\theta^{-(n-1)}+\theta^{-(N-n-1)}\right].
$$
The two exponents use the nearer end of the support at each respective boundary. Cauchy–Schwarz and the variance bound $(\sup-\inf)^2/4$ give the thermal covariance bound
$$
 |\operatorname{Cov}_N(F,G)|
 \le\frac{\operatorname{osc}G}{4}
       \Big(\sum_i\operatorname{osc}_i F\Big)
       \left[\theta^{1-n}+\theta^{1-(N-n)}\right].
$$
This holds irrespective of the spatial separation. On an isotropic four-torus one may take Euclidean time along a coordinate of largest separation. Every array at a base stays within one slab.

In temporal gauge a temporal plaquette away from the seam uses two spatial links. Two single-face temporal observables therefore have prefactor at most $2\beta^2$. A spatial plaquette uses four links, giving prefactor $4\beta^2$ if it is the first observable. For mixed arrays with at most six marked faces per base put $M_b=(\beta+2\beta^2)\sum_{p:v}|b_p|^2$. Section 1 gives $\|O_v(b)\|_\infty\le M_b$ and there are at most $3\cdot2+3\cdot4=18$ auxiliary spatial links in its support. Thus $18M_bM_d$ suffices for the general pair. At $\beta=0.16$, the certified conservative $\theta=2.289424$ and $N=32,n=16$ give the numerical bound on the two-temporal-face fourth derivative recorded in `wilson-checks.txt`. This is uniform actual four-dimensional decay, at a fixed strong bare coupling. It does not cover the increasing-$\beta$ continuum path.

The companion `YM-G03e-positive-angle-energy-mixture.md` gives a positive comparison that uses normalized responses at a distribution of angles. It holds exactly in the finite Wilson measure.

## Reproduction

From the G03e evidence directory run `python3 orbit_check.py` and `python3 wilson_control.py`. Compare their outputs with `orbit-checks.txt` and `wilson-checks.txt`. The first uses rational arithmetic and the 24 proper signed coordinate permutations at each base. The second uses 55-digit mpmath radial Haar quadrature and independent Bessel functions, and rational positive-series tails for the sign of the three-state overlap. The orbital response calculation uses original face variables; the character calculation uses electric labels. A continuum mass gap, a general sign at arbitrary four-dimensional separations, and the corresponding uniform decay estimate at increasing bare coupling remain open.
