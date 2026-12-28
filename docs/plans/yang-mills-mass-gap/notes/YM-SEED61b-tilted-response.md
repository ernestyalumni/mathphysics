# YM-SEED61b. High moments of the signed Wilson height response

## Result

Keep the ordinary SU(2) Wilson law and parameters of SEED61. Use
\[
 1\le R\le L^{1/4},\quad
 2\le p\le C_0\sqrt T,\quad
 b=\delta R^4,\quad \tau=\delta^2R^5/T,\quad \sigma=\tau/R .
\]
For the SEED51 real probe \(H_n=F_n(h)\) in color n set \(c_R=(\Pi h,h)\), where \(\Pi=d_1d_1^*A_4^{-1}\). For an oriented orthonormal color basis \(i,j,n\) use the **same** infinite signed matrix B as in SEED57 and the original six-component root residuals of SEED61,
\[
 T_R=(\Pi B\mathsf S)^*(\Pi B\mathsf S),\qquad
 \mathcal U_n=\sum_{l=i,j}u_l^{\mathsf T}T_Ru_l,\qquad
 \mathcal C_d X=E_d X-EX .
\]
For large coupling and \(0\le t\le1\), I obtain
\[
 \boxed{\begin{split}
 \|\mathcal C_d\mathcal U_n\|_p &\le CR^5/T,\\
 \left\|\mathcal C_d\cos(tH_n)+
       \frac{\delta^2t^2}{2} e^{-t^2c_R/2}\mathcal C_d\mathcal U_n
                                             \right\|_p &\le C\sigma .
 \end{split}}                                                       \tag{1}
\]
Constants are uniform in n, t and p in this range, for each fixed \(C_0\). This extends the second-norm estimate SEED59b (1) to the same moment range as the leading square in SEED60b (9). In particular the **whole** height prediction costs \(C\tau\) in these norms. Section 5 treats rare exterior readings and changes of law.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED8b and SEED51–61 as cited. Author-side readers checked the conditional multiplication, centering and radial errors. The PI supplied the Rényi and electric-source corollaries for the leading square. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED8b-growing SEED51-prediction SEED54c-cosine SEED55-centered SEED55b-sources SEED57-signed SEED57b-pairs SEED57e-signed-response SEED58b-response SEED59b-height-grid SEED60-rotation SEED60b-empirical SEED61-conditional-moments
do
    git show 349557f9a:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. Keep both variations inside the observation radius

Use \(h_{12}=R^5 A_{\rm sp}^3\psi(\cdot/R)\) on the time-zero slice, zero elsewhere, with the SEED51 bump. Write \(H=H_n,\ C_t=\cos(tH),\ S_t=\sin(tH)\). Use a real bounded exterior multiplier Y with \(\|Y\|_{p/(p-1)}\le1\), centered unless explicitly allowed otherwise. Any source X costs at most \(\|X\|_{p;k}\) against Y and a bounded trigonometric factor by conditional Hölder. Here \(O_*(a)\) denotes a bound \(C_{k,C_0}a\) in the SEED61 mixed norm for every fixed \(k\ge2\) and \(C_0\). Products of a fixed number of these errors multiply their bounds by SEED61 (7). This keeps the inner moment orders fixed.

Use the SEED51 potentials \(v=d_1^*A_4^{-1}h,\ w=d_2A_4^{-1}h\). Change the two auxiliary radii from SEED54c to
\[
 \begin{split}
 D&=\lfloor2^{-18}L\rfloor,\quad D'=\lfloor D/8\rfloor,\quad
 v_D=\chi_D v,\quad w_D=\chi_D w,\quad v'=\chi_{D'}v,\\
 e_D&=h-d_1v_D-d_2^*w_D,\quad W=F_n(e_D),\quad
 W'=W+Z_{v_D-v',n}.
 \end{split}
\]
All faces in the action and cube incidences and their coordinate swaps lie within K for large coupling. The h incidences fit inside \(D'\). Both variations and all point variations used below miss the exterior. By SEED51 (2)–(3),
\[
 \|e_D\|_{\ell^1}\le CR^8/L^6,\quad
 \|v_D-v'\|_{\ell^2}\le CR^8/L^7,\qquad
 W,W'=O_*(R^8/L^6)=O_*(b^2).                                      \tag{2}
\]
Use SEED61 (1),(6) for the last statement. Also \(\partial_{v',n}W=0\) exactly. The varied raw links miss each face in the support of \(e_D\) and the induced frame rotates about n.

Use the color n for an unsubscripted score direction. Define \(Q=\delta F_i^{\mathsf T}B^\chi F_j\) by SEED57 §1 with \(v_D,w_D\) at every incidence. Set
\[
 \begin{split}
 J&=W+Q,\quad \mathcal D=H-Z_{v_D}-J,\quad H-Z_{v'}=W'+Q+\mathcal D,\\
 \Omega&=\partial_{v_D}H-c_R,\quad \Omega'=\partial_{v'}H-c_R,\\
 A&=J(H-Z_{v'})+\partial_{v'}J
   =WW'+(W+W')Q+Q^2+J\mathcal D+\partial_{v'}Q .
 \end{split}
\]
The smooth cutoff preserves skew symmetry and all absolute estimates of SEED57 (4)–(5), by multiplying the individual potential coefficients before summing. For \(B^\chi-B\) these shell estimates start at \(D-O(1)\). In particular its absolute entry sum is \(O(R^8/L^4)\) and the counting second norm of its row absolute sums is \(O(R^8/L^5)\). This also handles shifted incidences at the cutoff. Thus \(Q,J=O_*(b)\) by SEED61 (1),(7).

The signed identity of SEED54c (9)–(10) and SEED57e §4 now reads
\[
 E[Y C_t]=-\int_0^t e^{-(t^2-u^2)c_R/2}
  E\!\left[Y\left\{
  [\mathcal D-u(t-u)J\Omega']S_u+
          [u\Omega+(t-u)A]C_u\right\}\right]du .                  \tag{3}
\]
Indeed differentiate \(E[Y C_t]\) and \(E[Y J S_t]\), inserting respectively the first and second scores. Both initial values are zero. The constant pairings are \(c_R\) for both cutoffs. The two integrating factors compose, leaving length \(t-u\) on the second source.

### 2. Polynomial costs and derivative bounds

The following table is for the actual local polynomial expansions in the scaled F's. The last column uses \(O_*\). The third is an upper bound up to a fixed factor on the sum of absolute deterministic coefficients.
\[
\begin{array}{c|c|c|c}
 \text{source}&\text{degree}&\text{mass}&\text{remainder}\\ \hline
 \mathcal D&3&\delta^2R^5&\delta^3R^6\\
 \Omega,\ \Omega'&2&\delta^2R^4&\delta^3R^5\\
 \partial_{v'}Q&2&\delta^2R^4&\delta^3R^6
\end{array}                                                        \tag{4}
\]
Here is the moment check for SEED55b (4)–(7). The real face correction to \(1-\delta^2|F|^2/2\) is minus half the squared real deficit, hence \(O_*(\delta^4)\) by SEED61 (8). Three telescoping steps on any \(O(r_x)\)-face swap product leave terms with three deviations and unitary factors, costing \(O_*(\delta^3 r_x^3)\) in total. Thus the linear and ordered cross-product coefficients in SEED55b (5) hold in these norms. The two three-face cube products there use only fixed further products, so their scaled cubic terms and the action cubic terms cost at most \(C\delta^2 r_x^2\) per unit incidence coefficient, with \(O_*(\delta^3r_x^3)\) error. Sum with SEED55b (7). For the two parallel derivatives on H the linear term vanishes and the frame term vanishes exactly. Use \(\|h\|_1\le CR^2\) and \(r_x\le CR\) there. For the last row differentiate the exact perpendicular factors in Q. The constant is zero and the linear coefficient costs \(C\delta r_x/R\), including the path sum, since \(\|v'\|_\infty\le C/R\) by SEED57e (3). The next error costs \(O_*(\delta^2r_x^2)\). Multiply by the incidence cost \(C\delta r_x\) before summing with the potential weights. There is no discarded spatial tail in (4).

Consequently (3) gives the preliminary centered estimate
\[
                         |E[Y C_t]|\le C b^2.                     \tag{5}
\]
Indeed \(A=O_*(b^2)\) and \(\delta^2R^5\le b^2\). This establishes centering with the required dual norm before it is used in further replacements.

Write \(v_f=v_f^L,\ D_f=d_1v_f,\ Z_l(f)=Z_{v_f,l}\) and \(\partial_{f,l}=\partial_{v_f,l}\). On face bases within K, the needed derivatives are
\[
 \begin{split}
 \partial_{f,l}F_m(g)&=(l\cdot m)D_f(g)+O_*(\delta r_g),\\
 \partial_{f,l}Z_m(g)&=(l\cdot m)\langle D_f,D_g\rangle+
                                        O_*(\delta(r_f+r_g)),\\
 \partial_{v',n}V_l(f)&=(n\cdot l)\langle d_1v',\delta_f-D_f\rangle+
                                        O_*(\delta LR),\\
 \partial_{f,l}H&=(l\cdot n)\langle D_f,h\rangle+O_*(\delta R^3),
                        \qquad |\langle D_f,h\rangle|\le C/R,\\
 \partial_{f,l}H&=O_*(\delta(R+R^2/\sqrt T))\quad(l\perp n).
 \end{split}                                                       \tag{6}
\]
For clarity, the score derivatives include the frame motion. The path sum \(B_a(x)\) of an outer variation a is deterministic. In a mixed action derivative the motion of the inner generator gives \(\delta\) times a score with cochain \(B_a v_g\) and commutator color as in SEED57b §2. Its support is interior. For \(a=v_f\) the path sum is bounded by the inverse cube on four runs. For \(a=v'\) it is \(O(L/R)\) here. Apply SEED61 (6). The fixed-generator part differs from its identity value by at most
\[
 O_*\left(\delta\sum_q r_q
             \left(\sum_{e\in q}|a(e)|\right)
             \left(\sum_{e\in q}|v_g(e)|\right)\right)
\]
by SEED61 (8), since the contributing faces and their swaps fit within \(2K\). For \(a=v_f\) use weighted Cauchy and the finite first radial moment of the squared inverse cube, giving \(C\delta\sqrt{r_f r_g}\). For \(a=v'\) use \(r_q\le CL,\ \|v'\|_{\ell^2}\le CR,\ \|v_g\|_{\ell^2}\le C\). Direct face insertions and frame motion cost \(O_*(\delta r_g)\) for a point direction and \(O_*(\delta L/R)\) for \(v'\). This proves the first three lines. The constant in the third is bounded by C. Use \(\|d_1v'\|_{\ell^2}\le CR\), the identity \(\langle d_1v',\delta_f-D_f\rangle=-\langle d_1v',D_f-\Pi\delta_f\rangle\) and the \(O(L^{-2})\) defect of SEED57b (4).

For the fourth line sum the first over h and use the inverse fourth power of \(D_f\) on the three-dimensional patch. In the last line the direct insertions have zero leading part. Summing the inverse cube against \(C R\delta\|h\|_\infty\) costs \(C\delta\log(2R)\). The remaining frame derivative uses face weights \(h(g)B_{v_f}(x_g)\) times \(\delta\). For their V terms use SEED61 (1) to pay \(C\delta R^2/\sqrt T\). Their combined score costs \(O_*(\delta R)\) by SEED61 (6), since the weighted sum of the \(v_g\)'s has counting second norm at most \(CR\) by the inverse-square convolution in SEED57b (5). This sharper perpendicular bound keeps the radial cost small when summing the two-color errors.

### 3. Pay the odd and even tests separately

For centered Y, local factors \(X,X'\) from \(F_l(f),V_l(f)\) and three local face components \(F_1,F_2,F_3\), I claim
\[
 \begin{split}
 |E[Y X S_t]|&\le C/(RT),\qquad |E[Y X X' C_t]|\le C/T,\\
                     |E[Y F_1F_2F_3 S_t]|&\le C/(RT).
 \end{split}                                                       \tag{7}
\]
For \(X=V_l(f)\) differentiate the first expectation in t and insert \(H=Z_{v'}+(W'+Q+\mathcal D)\). Integrate the score. Differentiation of the cosine gives the damping \(tc_R\) on the left. The initial sine is zero, and the right side costs at most
\[
         C\left[b/\sqrt T+b^2+\delta LR+\delta^2R^4/\sqrt T\right].
\]
These are respectively the product with the remainder of H, the constant in the third line of (6) paired with (5), the derivative error, and the \(\Omega'\) term. This fits \(C/(RT)\), using \(\delta LR^2T\le C\). To add the point score back use the fourth line of (6) on the sine, with (5) and \(\delta R^3\le C/(RT)\).

For two residuals use (1) of SEED61 directly. For each added score the derivative on its partner gives a bounded multiple of (5) and \(O_*(\delta L)\) error. The derivative on the cosine gives \(O(1/R)\) times the one-factor sine plus \(O_*(\delta R^3)\) times the remaining factor. For the triple replace each ordinary component successively by its residual. A removed score differentiates either partner, leaving a one-factor sine and \(O_*(\delta L)\) errors, or differentiates the sine, leaving \(O(1/R)\) times a two-factor cosine and the fourth-line error in (6). Three residuals cost \(O(T^{-3/2})\). Since \(\delta L\le C/(RT)\) and \(R\le\sqrt T\), this proves (7).

The source prices in (3) are now
\[
 \begin{split}
 |E[Y\mathcal D S_t]|&\le C(\delta^2 R^5/(RT)+\delta^3R^6),\\
 |E[Y\Omega C_t]|+|E[Y(\partial_{v'}Q) C_t]|
                     &\le C(\delta^2 R^4/T+\delta^3R^6),\\
 |E[YJ\mathcal D C_t]|+|E[YJ\Omega' S_t]|&\le C b\delta^2R^5 .
 \end{split}                                                       \tag{8}
\]
Apply (4),(7) for the first two and the fixed-product rule for the last. Each right side is \(O(\sigma)\) by \(\delta R^2 T+bRT\le C\). The remaining terms of A require a sharper bound than \(Q=O_*(b)\).

### 4. The two-color square and the common response

Use the counting matrix on the local faces
\[
 G_{fg}=D_f(g)+D_g(f)-\langle D_f,D_g\rangle
       =\Pi_{fg}-\langle E_f,E_g\rangle,\qquad E_f=D_f-\Pi\delta_f .
\]
Here \(\|E_f\|_{\ell^2}\le C L^{-2}\) and \(\|G\|_{\rm op}\le C\) by SEED57b (4). In \(E[Y C_t Q^2]\), replace each same-color pair \(F_l(f)F_l(g)\) by \(G_{fg}+V_l(f)V_l(g)\) as an integrated identity with error. Indeed the difference before subtracting G is \(Z_l(f)F_l(g)+V_l(f)Z_l(g)\). On integrating both scores, the leading derivatives on their partners add to G. The leading derivatives on the other color vanish, including on its residuals. The derivative on \(C_t\) uses the last line of (6). All remaining factors have bounded mixed norms. With the radial entry sums of SEED57 (5) the absolute integrated error for the two replacements together is at most
\[
                         C b^2\delta(R+R^2/\sqrt T).              \tag{9}
\]
This calculation also permits uncentered Y. It uses the conditional law under the same exterior throughout.

The double G term is a constant of magnitude at most \(C\delta^2 R^3\) times \(E[Y C_t]\) by the Hilbert–Schmidt bound on \(B^\chi\). With neither G, the residual product has
\[
     \delta V_i^{\mathsf T}B^\chi V_j
                      =O_*\big(\delta(R^5/L^2+R^8/L^5)\big).
\]
Indeed the translation errors in SEED61 (1) cost \(C(r_f+r_g)/L^2\) per pair before coefficients since \(T\ge L\). Sum radially. The two constant inputs cancel for the infinite B by SEED57 (2), and the omitted coefficients cost \(CR^8/L^4\) times \(O_*(1/T)\).

With one G, for each \(l=i,j\) the quantity paired against \(YC_t\) is \(\delta^2 X^{\mathsf T}G X\) with \(X=B^\chi V_l\) up to sign. Extend by zero on the lift. The needed bounds are
\[
 \begin{split}
 X^{\mathsf T}G X-\|\Pi X\|_{\ell^2}^2&=O_*(R^8/L^5),\\
 \|\Pi X-\Pi B\mathsf S u_l\|_{\ell^2}
                         &=O_*(R^4/L^{3/2}+R^8/L^{11/2}),\\
 \|\Pi B\mathsf S u_l\|_{\ell^2}&=O_*(R^{5/2}/\sqrt T).
 \end{split}                                                       \tag{10}
\]
The first difference is minus the squared norm of \(\sum_f X_f E_f\). Use the counting first norm of \(B^\chi\), the defect and SEED61 (1). In the second line first take the row absolute sums weighted by \(r_g\) against the translation error. Their counting second norm is \(O(R^4)\). Then add the row tail \(O(R^8/L^5)\) on the constant input. Minkowski permits the counting second norm outside both probability norms for these estimates. The last line uses the projected SEED57 (2). It proves the first line of (1) by conditional Jensen.

To check the remaining scales, the bounds below are divided by \(\sigma\) and omit only fixed constants. In the double G row take Y centered.
\[
\begin{array}{c|l}
 \text{term} & \text{normalized upper bound}\\ \hline
 (9)&\delta R^5T\\
 \text{double G with (5)}& b^2T/R\\
 \text{neither G}&R^6T/L^4+R^{12}T/L^{10}\\
 \text{defect in (10)}&R^4T/L^5\\
 \text{difference of squared projected norms in (10)}
                    &R^4T/L^3+R^{5/2}\sqrt T/L^{3/2}
\end{array}
\]
All are bounded since \(R^4\le L,\ T\le8L^{3/2}\) and \(\delta\le L^{-3}\). We have proved for centered Y that
\[
             E[Y C_t Q^2]=\delta^2 E[Y C_t\mathcal U_n]+O(\sigma).
                                                                    \tag{11}
\]

At \(t=0\) with **arbitrary** unit-dual Y, keep the double G bound \(C\delta^2R^3\). Every other row still applies. The leading price \(\tau\le\delta^2R^3\) since \(R^2\le T\). By duality and conditional Cauchy–Schwarz,
\[
 \|E_d Q^2\|_p\le C\delta^2R^3,\qquad
 |E[Y (W+W') Q C_t]|\le C b^2\delta R^{3/2}.                       \tag{12}
\]
For the second inequality use (2) in \(\|\cdot\|_{2p;2}\) and \(\|Q\|_{2p;2}^2=\|E_d Q^2\|_p\). Its cost divided by \(\sigma\) is at most \(C\delta R^{11/2}T\le C'L^{-1/8}\). Also \(WW'=O_*(b^4)=O_*(\sigma)\). This pays every mixed term without a moment interpolation loss.

Finally let \(X,X'\) be two origin residuals of the same perpendicular color and \(B_0(t)=E[YXX'C_t]\). Differentiating and integrating the second score gives
\[
 |B_0'(t)+tc_R B_0(t)|
  \le C\left[b/T+\delta LR/\sqrt T+\delta^2R^4/T\right]
                                                   \le C'/(RT).
\]
The constant part of each residual derivative vanishes by perpendicularity in (6). The untouched residual costs \(O_*(1/\sqrt T)\). Since \(T_R\) has fixed size and norm \(O(R^5)\), (11) becomes
\[
             E[Y C_t Q^2]=
              \delta^2 e^{-t^2 c_R/2} E[Y\mathcal U_n]+O(\sigma).
\]
In (3) the damping factors now multiply to \(e^{-t^2c_R/2}\) and the integral of \(t-u\) is \(t^2/2\). Equations (8) and (12) pay all the other terms. The overall sign in (3) is negative. For an arbitrary bounded unit-dual exterior test subtract its mean, at cost at most two in dual norm. Duality gives the second line of (1).

### 5. Simultaneous heights and changes of law

Write \(\mathscr R_n(t)\) for the exterior variable inside the norm on the second line of (1). In fact
\[
 \sup_{0\le t\le1}\|\mathscr R_n'(t)\|_p+
             \left\|\sup_{0\le t\le1}|\mathscr R_n(t)|\right\|_p
                                                       \le C\sigma . \tag{13}
\]
To see this, keep the two differential equations before (3). For centered Y the second equation has zero initial value and source \(E[Y(A C_t-tJ\Omega'S_t)]\). Its solution is
\[
 E[Y J S_t]=\delta^2 t e^{-t^2c_R/2} E[Y\mathcal U_n]+O(\sigma)
\]
by (8),(11)–(12) and the last damping calculation. Insert in the first equation to get
\[
     |E[Y(\mathscr R_n'(t)+tc_R\mathscr R_n(t))]|\le C\sigma .
\]
Duality and (1) give the derivative bound since \(c_R\) is uniformly bounded by SEED8b (8) for large R and by the counting norm of h on bounded R intervals. At a fixed regulator H is bounded and conditional expectations have versions differentiable in t by integration in the regular conditional law. Starting from zero, integrate the absolute derivative and apply Minkowski to obtain the supremum bound. No net of heights is required.

For fixed n define
\[
 Z_1=\sup_{0\le t\le1}|\mathcal C_d C_t|,\qquad
 Z_2=\sup_{0\le t\le1}|\mathscr R_n(t)|,\qquad
                  a_1=\tau,\quad a_2=\sigma .
\]
The same conclusions hold for the spherical averages taken **before** the supremum by Minkowski. In the signed term this replaces \(\mathcal U_n\) by two thirds of the sum of the three color quadratics. The bound is uniform in the choice of a fixed n. It makes no assertion about a supremum over n inside the norm.

Take \(q=\sqrt T/2,\ r_*=q/(q-1)\) for sufficiently large T. Equations (1),(13), Markov at \(2q\) and Hölder imply for either j and any density \(\Lambda\ge0,\ E\Lambda=1\),
\[
 \begin{split}
 \Pr(Z_j>C a_j)&\le C'e^{-c\sqrt T},\\
 E[\Lambda Z_j^2]&\le C'' a_j^2
               \exp\!\left(D_{r_*}(\Lambda)/q\right),\qquad
 D_r(\Lambda)=\frac{\log E\Lambda^r}{r-1}.
 \end{split}                                                       \tag{14}
\]
Indeed \(\|\Lambda\|_{r_*}=\exp(D_{r_*}/q)\). Thus the two scales hold in tilted second norm if \(D_{r_*}\le A\sqrt T\) for fixed A. This includes conditioning the price on any event of probability at least \(\exp(-A\sqrt T)\). The exception from just the ordinary second-norm estimate for the remainder at threshold \(\tau=R\sigma\) was \(O(R^{-2})\). The first line of (14) gives an exponentially small exception already at a fixed large multiple of \(\sigma\).

For example use the common-frame electric differences \(D_j=Y_j-Y_{j+1}\) of SEED60 (2) on m crossings of an axis of period N. Put \(\rho=(m-1)/N\), let I be the marked sites and take fixed deterministic ambient coefficients \(a^{\rm el}_j\). For \(U=\sum_j a^{\rm el}_j\cdot D_j\) set \(\Lambda=e^U/Ee^U\). Each difference has mean zero. For an ordinary transverse edge the site gauge action at time zero kills the vector mean, including at the closing seam. On a loop it kills the imaginary part and time translation equates the means of the unrotated real parts. Jensen gives \(Ee^U\ge1\). By convexity of the log moments and the joint estimate of SEED60 with twice the sources,
\[
 D_{r_*}(\Lambda)\le D_2(\Lambda)\le
 \rho |I|\log H_\theta+
        2\beta^{-1}e^{8\rho\theta}\sum_j |a^{\rm el}_j|^2 .          \tag{15}
\]
Here \(H_\theta\) is the one-site heat density supremum there. A right side at most \(A\sqrt T\) suffices for (14). Neither this example nor (14) requires the density to be measurable in the exterior.

**Which prediction is priced.** In (14) the variables use the original \(E_d,E\). For an exterior-measurable density the conditional expectation given that exterior is unchanged almost surely under the tilt, and subtracting the new unconditional mean centers each original response under the tilt. This also preserves (14) up to a fixed factor by the triangle inequality. For general densities no comparison to prediction computed under the new conditional law follows. In particular (15) alone does not change the Wilson interaction inside the calculation.

For the original finite height basis of SEED59b §2, (14) applies after the bounded deterministic basis change there. Only the first coordinate carries the \(\tau\) price, and every other coordinate costs \(O(\sigma)\). For a fixed list the rowwise squared prices under a common admissible density still sum to at most \(C_A N_{\rm grid}(\tau^2+(q_{\rm list}-1)\sigma^2)\) at \(N_{\rm grid}\) translated centers, allowing their own exteriors. The basis and its normalization are the original ones. The result does not give a lower bound on a new Gram under a tilt.

## Not done / not checked

**GAP:** The height supremum in (13) does not bound all normalized linear combinations of a growing list. A large physical grid still pays the number of centers. The common interface complement, conditional corner, normalized operator errors and both trace tails in SEED59b (6) remain. At \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) use the actual coupling, cutoff first at fixed outer index, then the same outer returns. No complete first-mask or continuum gap estimate follows.

## Resume here

A tilt on the exterior leaves the observed conditional law intact. For an interior source, isolate exactly the additional conditional covariance in the numerator and the conditional normalizer. Test a gauge-compatible family of such sources, keeping the common quadratic and pricing the change of the conditional expectation itself.
