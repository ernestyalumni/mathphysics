# YM-SEED71qvzxoz. A path test starting on ordinary Wilson rings

## Result

Use OY on the same spatial cube at the same coupling. Write \(H=Z_{2m}/Z_m^2\), \(N=3(2m)^3\). Call a subset J of the N spatial links a flag array and put \(n=|J|\). The field U comprises all links in the two cylinders, including their initial slices. The positive weight at field x on \((U,J)\) is \(h_J(U)e^{xn}\). In particular \(h_\varnothing\) gives two independent m-rings and \(h_{\rm all}\) gives one \(2m\)-ring.

Start a forward path on the two ordinary m-rings with empty flags. At increasing real values x perform reversible updates of the field and flags for that x. The random or fixed list of x's must be independent of the sampled path. Record
\[
                  W=-\sum_j x_j(n_j-n_{j-1}).
\]
In reverse start on the ordinary \(2m\)-ring with full flags and use the reversed schedule. Define W on a reverse record by reading it in forward order. Use the bounded scores
\[
 A_F=1_{\{\text{finish full}\}}\min(1,e^W),\qquad
 A_R=1_{\{\text{finish empty in reverse}\}}\min(1,e^{-W}).
\]
Then
\[
       \boxed{\qquad E_F A_F=H E_R A_R,\qquad
                         H\ge E_F A_F .\qquad}                     \tag{1}
\]
This permits a one-sided test on the original short rings alone, or the signed test \(E_F A_F-(17/18)E_R A_R\ge0\) when \(E_R A_R>0\). In the latter test an asymptotic \(o(1)\) error suffices if the denominator has positive liminf. The threshold is the one in OY. No intermediate equilibration assumption enters (1). Poor path overlap can make both scores practically zero.

For a Poisson schedule, §2 gives a sufficient condition for overlap in terms of an integrated inverse generator applied to the **count alone**. Section 3 removes any need to estimate its infinite-time tail if a finite-lag remainder is paid. Sections 4–5 show why moves that change few flags at a time are expensive and what changes for a moving interface.

**Conjectured** finite paper derivations under the program convention. **Source-claims** for the transfer. Background on forward and reverse work identities includes [Crooks](https://doi.org/10.1103/PhysRevE.60.2721), [Bennett](https://doi.org/10.1016/0021-9991(76)90078-4), and the [lattice application of Caselle and collaborators](https://arxiv.org/abs/1604.05544). Integrated equilibrium correlations also occur in the [linear-response metric of Sivak and Crooks](https://doi.org/10.1103/PhysRevLett.108.190602). The path affinity estimate below is a direct finite-speed Hilbert space inequality. The argument retains the hard endpoint events and does not use a linear-response approximation.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 4dbad45f1 "$N" | grep -E 'qvzxoy-|YM-R(15-|66-|461-|465-|482-)'
~~~

## 1. The two path measures

Let P be the forward record law and Q the reverse record law read forward. Include the schedule in the record, with the same probability law in either orientation. At a fixed schedule let \(K_x\) be any Markov kernel reversible for the probability \(\pi_x\) proportional to \(h_J e^{xn}\). It may depend on the schedule provided the reverse operation uses the same kernel for the corresponding step. A Gibbs update of one flag uses just the changed plaquettes and its field factor. A random choice of individual Gibbs updates is reversible. A deterministic sweep can instead be listed as separate operations with their order reversed in the reverse path. All transitions keep the **exchanged terminal half weights** of OY.

On the common support \(n_0=0,n_{\rm end}=N\), detailed balance gives
\[
                         dQ/dP=e^W/H .                            \tag{2}
\]
Indeed the successive joint kernel measures contribute \(h_{J_{j-1}}(U_{j-1})/h_{J_j}(U_j)\) times \(e^{-x_j(n_j-n_{j-1})}\). These cancel the ratio of endpoint unnormalized densities, leaving the ratio of the two partition values. At finite fields all weights are strictly positive. This measure argument also covers updates with rejection atoms or frozen coordinates. Outside the common endpoints, P and Q have disjoint support. Now integrate the lesser of \(dP\) and \(H\,dQ\), giving (1). A zero-step path has zero scores.

Put \(\mathcal A=\int\sqrt{dP\,dQ}\). Since \(H\le1\),
\[
 E_R A_R\ge 1-\operatorname{TV}(P,Q)
               \ge1-\sqrt{1-\mathcal A^2},\qquad
 E_F A_F\ge H-\sqrt{1-\mathcal A^2}.                              \tag{3}
\]
The first comparison follows by integrating \(\min(dP/H,dQ)\), the second by Cauchy on the square-root sum and difference. The last follows by multiplication. These are lower bounds on overlap, not an independent lower bound on H.

## 2. A nonasymptotic overlap bound

Use a Poisson process on the real x axis with deterministic intensity \(r(x)>0\) and finite mean count \(M=\int r\). At an event apply \(K_x\). Assume a measurable family of reversible kernels on this common space. Use the square root \(\psi_x\) of the stationary density relative to product Haar times counting measure. The endpoints \(\psi_{-\infty},\psi_{+\infty}\) are the two ordinary square roots supported on their required flags. At fixed box
\[
          \psi'_x=\tfrac12(n-E_xn)\psi_x,\qquad
          \|\psi'_x\|^2=\chi_x/4,\quad \chi_x=\operatorname{Var}_x(n).
\]
The derivative is integrable in norm because the finite flag weights concentrate on their extreme counts exponentially in \(|x|\) for each fixed box.

Let \(\widehat K_x\) be K transported to the common square-root space by multiplication by \(\psi_x\), and \(H_x=I-\widehat K_x\). These are bounded self-adjoint operators with \(0\le H_x\le2I\) and \(H_x\psi_x=0\). Let
\[
    v'= -r H_x v,\qquad v(-\infty)=\psi_{-\infty}.
\]
The solution exists by the absolutely convergent ordered integral series. Then
\[
            \mathcal A=\langle\psi_{+\infty},v(+\infty)\rangle .
\]
For fixed event locations the affinity is the matrix element of the ordered product of the \(\widehat K_{x_j}\) between those two vectors. This follows by inserting the square roots of the detailed-balance ratios in the forward integral, keeping both hard endpoints. Averaging the products over the common Poisson schedule yields the stated equation, including the no-event factor \(\exp(-M)\). Affinity here is for the path **with** the recorded schedule.

Write \(f_x=n-E_x n\), and define
\[
 G_x=\langle f_x,(I-K_x)^{-1}f_x\rangle_{\pi_x},\qquad
                I_*=\int_{\mathbb R}\frac{G_x}{8r(x)}\,dx .
\]
The inverse means the spectral integral of the reciprocal, infinite if f has nonzero mass in the null space or the integral diverges. A zero vector costs zero. If finite then
\[
 1-\mathcal A
   \le \sqrt{I_*(1-\mathcal A^2)},\qquad
           \mathcal A\ge(1-I_*)/(1+I_*).                            \tag{4}
\]
Indeed \((\langle\psi_x,v\rangle)'=\langle\psi'_x,v\rangle\).
Bound by \(\frac12\sqrt{G_x}\|H_x^{1/2}v\|\) by spectral Cauchy. The integral of \(2r\|H_x^{1/2}v\|^2\) is \(1-\|v(+\infty)\|^2\le1-\mathcal A^2\). A second Cauchy inequality and rearrangement prove (4). This bound uses the whole real field line. In particular the full-flag endpoint has no unpriced truncation relative to H.

For fixed kernels the infimum of \(I_*\) over rates with mean M is
\[
              \frac{(\int\sqrt{G_x}\,dx)^2}{8M}.                   \tag{5}
\]
Use Cauchy and choose rates proportional to \(\sqrt{G_x}\) when integrable and nonzero, adding an arbitrarily small strictly positive integrable tail if needed. Implementing the optimum needs the profile or a proved upper envelope.

## 3. A finite stationary correlation test

For any square-integrable trial \(g_x\) on the stationary space put
\[
 \mathcal E_x(g)=\langle g,(I-K_x)g\rangle_{\pi_x},\quad
 R=\tfrac12\int\|f_x-(I-K_x)g_x\|_{\pi_x}\,dx,\quad
 I_g=\int\mathcal E_x(g_x)/(8r(x))\,dx .
\]
The same proof, using \(\|v\|\le1\) on the residual, gives
\[
           1-\mathcal A\le R+\sqrt{I_g(1-\mathcal A^2)} .          \tag{6}
\]
For example \(R+\sqrt{I_g}\le1/2\) ensures affinity at least \(1/2\). No uniform lower bound on a spectral gap is required.

At each x choose a finite integer l and use \(g_x=\sum_{i=0}^{l-1} K_x^i f_x\).
Writing \(C_j(x)=E_{\pi_x}[f_x(X_0)f_x(X_j)]\) for the stationary correlations at fixed field, the residual squared is \(C_{2l}(x)\) and
\[
             \mathcal E_x(g_x)=\sum_{i=0}^{l-1}
                                 (C_i(x)-C_{i+l}(x)).
\]
These are exact finite-lag tests, including the remainder. The path scores (1) themselves do not require stationary runs at intermediate fields. In contrast these proposed inputs for (6) do.

## 4. A quadratic work obstruction for short moves

Suppose each application of K changes n by at most b. Then (5) alone needs order \((N/b)^2\) events to give a fixed positive affinity bound, since
\[
   \chi_x^2\le G_x\mathcal E_x(n),\qquad
   \mathcal E_x(n)\le b^2/2,\qquad
   \int_{\mathbb R}\chi_x\,dx=N .
\]
The last identity differentiates the mean count from zero to N. Similarly
\(N(1-R)\le2 b\sqrt{M I_g}\)
by testing the residual in §3 against \(f_x\), using \(\|f_x\|\le N/2\) and integrating. This concerns \(R<1\).

There is a stronger result for the **actual path overlap**. Write \(L=N/b\). For every \(s\ge0\),
\[
   \mathcal A\le
       \exp[-s L+M(\cosh s-1)]\le
       \exp[-s L+M s^2]\quad (0\le s\le1).                       \tag{7}
\]
To see this, conjugate the evolution of §2 by multiplication \(D_s=e^{s n/b}\). The symmetric part of
\(D_s\widehat K_x D_s^{-1}\)
has kernel obtained by multiplying the nonnegative kernel measure of \(\widehat K_x\) by \(\cosh(s(n-n')/b)\). Its quadratic form on a unit vector is at most \(\cosh s\), by inserting absolute values and using contraction. This works for singular transitions by integrating against the stationary joint measure. Thus the conjugated norm grows by at most the exponential of \(M(\cosh s-1)\). The starting and final count supports supply the factor \(e^{-sL}\). Taking \(s=\min(1,L/(2M))\) gives
\(\mathcal A\le\exp[-\min(L/2,L^2/(4M))]\) for positive M.

For any schedule,
\[
 E_F A_F=\int\min(dP,H\,dQ)\le\sqrt H\,\mathcal A,\qquad
 E_R A_R\le\mathcal A/\sqrt H .                                    \tag{8}
\]
Hence if H is bounded below, \(L\to\infty\) and \(M=o(L^2)\), both acceptance means vanish for this Poisson scheme. No unknown correlation time enters (7)–(8).

For a deterministic schedule of positive semidefinite reversible steps with the same jump cap b, an analogous bound is
\[
           \mathcal A\le e^{-sL+C j s^2},\qquad 0\le s\le1,           \tag{9}
\]
where j counts only steps that may change the count. Indeed, for one transported step K its conjugate is \(K+E+J\), with E self-adjoint of norm at most \(\cosh s-1\) and J skew-adjoint of norm at most \(\sinh s\), by the same kernel comparison. For a unit vector w put \(d=\|(I-K)w\|\). Then \(\|Kw\|^2\le1-d^2\) by \(0\le K\le I\), and
\[
     \|(K+J)w\|^2\le1-d^2+2d\sinh s+\sinh^2s
                                 \le1+2\sinh^2s .
\]
Use zero real part of \(\langle w,Jw\rangle\) in the cross term. Adding E costs \(O(s^2)\) in norm. Count-preserving steps commute with the multiplier and need only be contractions. Taking the product proves (9). The positivity condition for this deterministic argument cannot simply be dropped.

## 5. Parallel flag redraws and an exact calibration

For a deterministic list of conditional heat baths there is a more informative bound. In each step condition on a retained variable. Suppose the count given that variable is a constant plus a sum of independent contributions, each ranging over an interval of length at most \(b_{ji}\) in step j. The heat bath redraws the whole conditional fiber. Use deterministic bounds valid for every retained value. Then
\[
             \mathcal A\le
   \exp\!\left(-\frac{N^2}{2\sum_{j,i}b_{ji}^2}\right).             \tag{10}
\]
With no allowed change the overlap is zero. Indeed a conditional expectation on a fiber is a rank-one orthogonal projection there. Conjugating by \(e^{s n}\) gives fiber norm
\(\sqrt{E e^{2s n}\,E e^{-2s n}}\).
The centered exponential bound for a variable of range b is \(E e^{u(X-EX)}\le e^{u^2 b^2/8}\), obtained by integrating the tilted variance bound \(b^2/4\) twice. Independence bounds the fiber norm by \(\exp(s^2\sum_i b_{ji}^2/2)\). Integrate by the direct sum over the retained data and optimize the product with the endpoint factor \(e^{-sN}\). Equivalently use the direct integral for continuous retained variables. Arbitrary reversible moves preserving n may be interleaved.

For independent single-flag conditional baths, even in parallel, the denominator sum counts the **total number of flags refreshed**. For a joint group it can cost the square of the number in that group. Thus correlated moves can evade this particular lower bound on the number of flag touches. This gives no guarantee of large overlap for any specified correlated move.

To check the order in (10) take the zero-coupling model, so the fields have common Haar distribution, all \(h_J=1\), and \(H=1\). Redraw all N flags independently at each of \(j=1,\ldots,k-1\), with probability \(\sin^2(j\pi/(2k))\) per flag, by choosing \(x_j=2\log\tan(j\pi/(2k))\). The count endpoints are deterministic. The affinity is exactly
\[
                 \mathcal A=\cos(\pi/(2k))^{kN}.
\]
Each successive pair of Bernoulli square-root vectors has that cosine as inner product, and the full refresh projects onto the product vector. Hence \(k\) proportional to N maintains a nonzero limiting overlap with order \(N^2\) flag touches. At the same zero coupling, redrawing the complement bit on the orbit \(\{J,J^c\}\) once at x zero gives affinity \(1/2\) from empty to full, at a single correlated update. Neither example estimates physical Wilson overlap.

A slow passage through a local seam and a rapid transition with a global correlated move therefore require different checks. In either case the unresolved physical input is a lower bound on the forward acceptance or a signed comparison of both bounded means on the matched sequence. A finite trajectory cannot replace that bound.

## 6. What if the joining move preserves the field off a narrow strip?

The following obstruction uses the physical Wilson law. It applies to arbitrary couplings subject to the specified exterior constraint, including correlated updates. Its analytic inputs are the **Source-claims** in SEED71qvzq §§2–6 (git pin `281a04c98`), for a gauge-invariant probe built from averaged short transports and a discrete co-closed test. We use the finite-torus estimates before the long-time limit. The Gaussian comparison and the test of a narrow radial interval are detailed below.

Let P be two ordinary time-m rings and Q the joined time-\(2m\) ring. Use their common coordinate labels with unchanged bulk time order. Select two spatial patches at the same position in the same labeled cylinder, at times \(j\) and \(m-k\), with \(j\ge0,\ k\ge1,\ b=j+k=o(\sqrt t)\). The short separation across the closing is b under P. Under Q the shorter separation is \(m-b\), much larger than the support of the probes below. Put
\[
              \eta=(b/\sqrt t)^{2/7},\qquad r=\lfloor\sqrt{t\eta}\rfloor .
\]
There is a nonnegative gauge-invariant reading Y of a single patch of diameter \(O(r)\), the same formula on both slices, such that
\[
 \Pr_P(|Y_1-Y_2|>\eta)\le C\eta,\qquad
 \Pr_Q(|Y_1-Y_2|\le 3\eta)\le C\eta.                              \tag{11}
\]
In particular **any** subprobability coupling with first marginal dominated by P and second by Q that preserves these two readings to within \(\eta\) each has mass at most \(C'\eta\). Indeed outside the P exception the two final readings must lie within \(3\eta\). This includes arbitrary gauge changes on each fixed patch. For any predetermined list of patch pairs of the same b the bound is \(C'\eta/\theta\) if every accepted path preserves at least a fraction \(\theta>0\) of the pairs, possibly selected after seeing the fields. Sum the two exception indicators over the list and integrate against the subcoupling. No independence of the patches, and no measurability of the selection beyond the preservation event, is needed.

The common path measure \(\min(dP_{\rm path},H\,dQ_{\rm path})\) in (1) supplies such a subcoupling on the initial and terminal fields whenever the move respects the constraint. Thus changing **all** flags in one jump while resampling links only in a time strip of width \(o(\sqrt t)\) around the joins gives vanishing mean forward acceptance, by choosing patches just outside that strip. If H stays bounded below, the reverse acceptance also vanishes. Larger time updates are not covered by this statement, nor is an arbitrary reidentification of distant patch labels.

### 6.1. Finite ring lag

Use the local variables \(K,W,\chi,\xi\) of qvzq (10)–(17). K is the quaternion Gram matrix of the averaged transports and W is the imaginary quaternion tested on its top line. The radial reading is \(Y=|W|\) on the separated-top-line region used for the cutoff \(\chi=\chi(\|K\|_{\rm HS}^2)\), extended by zero when \(\chi=0\). It is gauge invariant because a phase choice conjugates W. The auxiliary cutoff \(\xi\) is supported where \(\chi=1\). With \(\delta_0=t^{-1/2}\), use qvzq on the finite even rings at hand. Its local arguments require axis lengths sufficient to realize the fixed enlarged boxes and the two reflection planes in §2 there. The spatial lengths \(2m\) and temporal lengths m or \(2m\) suffice, since \(\sqrt t=o(m)\). Equivalently use the smaller half of the minimum period in the local estimates. The tree strips, reflection doublings, Gaussian predictor and integration by parts all precede taking the time-length limit.

Let \(F_\omega=\chi e^{i\omega Y}\). In a single m-ring the squared error of predicting \(F_\omega(X)\) from \(X+\delta_0 G\) is at most \(C(1+\omega^2)/r\), G a fresh ambient standard Gaussian. Indeed the estimates through qvzq (22) apply to the same local matrices, with \(\delta_0 r\le1\). The final bounded-cosine step there uses a linear error u of second moment \(O(1/r)\) and a remainder v of first moment \(O(1/r)\). For the complex exponential of the radius the squared change is at most \(C(1+\omega^2)(|u|^2+|v|)\), by using the bounded range on the second increment. No differentiation of the norm at zero is necessary.

Here is the finite-ring version of the prediction comparison. Use \(D_0=a(x)a(y)e^{-t|x-y|^2/2}\) as in OW §2 and let \(B=T^{m-1}\) be the positive return with both a nonnegative kernel and a positive operator. The aligned pair law
\[
                    D_0(x,y)B(y,x)\,dx\,dy/Z_m
\]
gives the correct gauge-invariant adjacent expectations and the actual one-slice marginals. Indeed the gauge projection on this step may be removed against the separate site invariance of B and each invariant reading. The one-slice claim also follows by \(D_0B=T^m\). In OW §2's Gaussian Cauchy construction replace the factor \(\phi(x)\) by a vector \(\Phi(x)\) with \(\langle\Phi(y),\Phi(x)\rangle=B(y,x)\), using the rows of \(T^{(m-1)/2}\) in a real space. The overlap integral gives the displayed aligned pair density. Expanding the squared difference of the two Gaussian features as in qvzq (3) gives
\[
 \tfrac12 E|F(X_0)-F(X_1)|^2
        \le E|F(X_0)-q(X_0+\delta_0G)|^2
\]
for each invariant F and predictor q. The last predictor-predictor term is bounded by its diagonal second moment by Cauchy on the positive pair density, with shared G. Apply to real and imaginary parts separately.

For real F the lag-b difference is at most b times the lag-one squared difference. Expand in the transfer eigenbasis and pair ordered entries. For eigenvalues \(l_i\ge l_j\), the weight before the nonnegative squared matrix element is proportional to
\((l_i^b-l_j^b)(l_i^{m-b}-l_j^{m-b})\).
For \(p=l_j/l_i\le1\) use \(1-p^b\le b(1-p)\) and \(1-p^{m-b}\le1-p^{m-1}\), with a zero pair contributing zero. This also handles the null space. Hence
\(E_P|F_\omega(X_j)-F_\omega(X_{m-k})|^2\le C b(1+\omega^2)/r\).
Average uniformly over \(0\le\omega\le1/\eta\). When both cutoffs equal one and the radial difference exceeds \(\eta\), the averaged squared difference is at least \(2\inf_{s\ge1}(1-\sin(s)/s)>0\). The probability that either cutoff is not one is at most \(C\delta_0^2 r^2\) by qvzq (15). Thus the first probability in (11) is at most
\[
              C\big[b/(r\eta^2)+\delta_0^2r^2\big]\le C'\eta .
\]

### 6.2. Testing an interval centered at the distant reading

On the long ring let \(v=Y_2\), a nonnegative number held fixed by all three vector fields \({\cal D}_i\) of qvzq §5 applied to the first patch. The varied links lie in a spacetime box of diameter \(O(r)\). The far reading can be held as a measurable parameter by integrating in the varied coordinates. On the first patch use
\[
 h_v(s)=\frac{\eta^2}{\eta^2+(s-v)^2}+
        \frac{\eta^2}{\eta^2+(s+v)^2},\qquad
 F_v(w)=\frac{w}{|w|^3}\int_0^{|w|} z^2 h_v(z)\,dz
              \quad(w\in\mathbb R^3).
\]
The even radial profile makes the primitive smooth at zero and
\(\operatorname{div}F_v=h_v(|w|)\). It obeys
\[
 \|F_v\|_\infty\le C\eta,\qquad
          |\nabla F_v(w)|\le C\sqrt{h_v(|w|)} .
\]
The first follows by integrating the two Lorentzians. For \(s=|w|\le v\), both summands on \([0,s]\) are at most the first summand at s. For \(s>v\) use \(\min(C,C\eta/s)\) for \(|F_v(w)|/s\). These bounds and the divergence formula give the derivative estimate, including at zero.

We need the squared version of qvzq (17):
\[
       \|\xi^{1/2}({\cal D}_i W-i)\|_{L^2}\le C\delta_0 r.           \tag{12}
\]
Here i on the right in the difference denotes the corresponding unit imaginary color. In qvzq (16) the varying columns have derivative bounded pointwise by \(C\delta_0\) on the cutoff, and each \(Q_x U_e-Q_y\) has second norm \(C\delta_0\) by the path estimate (8) there and normalized column Cauchy. Sum with \(\|\alpha\|_1\le Cr\). For the direct term all transported factors have norm at most one. The restricted second norm errors of \(Q_x,Q_y,B_x\) from the common frames are \(O(\delta_0 r)\), as follows by qvzq (8), the uniform projection gap in (15) and the normalized root averages. The framed unit edge has the same or smaller error. Telescoping the products in second norm and using the nonnegative weights \(\alpha_e^2/\|\alpha\|_2^2\) proves (12). This strengthening uses boundedness of each undifferentiated factor and of the column derivatives on the cutoff.

Let \(T_*=E_Q[\xi h_v(|W|)]\). Integrate the three derivatives of \(\xi F_{v,i}(W)\) as in qvzq (14)–(17). The divergence of the Wilson vector fields has uniformly bounded second norm. Together with the cutoff derivatives this costs \(C\eta\). For the derivative errors in (12) use Cauchy against \(\xi^{1/2}\nabla F_v(W)\), giving
\[
         T_*\le C\eta+C\delta_0 r\sqrt{T_*},
       \qquad T_*\le C'(\eta+\delta_0^2r^2).
\]
Since \(h_v(s)\ge1/10\) for \(|s-v|\le3\eta\), and \(E_Q(1-\xi)\le C\delta_0^2r^2\), this proves the second part of (11). The width is in lattice steps. It is far smaller than a fixed physical width, so this exclusion alone leaves the physical question open.
