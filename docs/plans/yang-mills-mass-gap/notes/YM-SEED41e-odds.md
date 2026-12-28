# YM-SEED41e. The actual orbit assignments survive a fine subdivision

## Result

For the original Wilson field the upper statistic obtained by revealing the unordered pairs in SEED41c §5 tends to **one** for a wide class of subdivisions. This holds with the **exact** orbit odds before estimating them by chord costs. The result also applies to raw skin odds. It uses no change in any of the one-skin or middle laws.

There are positive constants \(R_0,C_0,c,C\) such that if
\[
  R\ge R_0,\qquad \beta\ge C_0 R^{10},\qquad
  s\ge C_0 R^3,\qquad 1\le d\le R,                                \tag{1}
\]
the overlap of the true ordered two-copy law of the two skin orbits at separation d with its one-end exchange is at most
\[
                       C\exp[-c(s/R^3)^3].                        \tag{2}
\]
Here R,d,s are integers. The same constants work anywhere on the nested path from skin 0 through s. Thus the result covers every adjacent cut simultaneously for sufficiently large fixed coupling and for growing coupling.

The proof strengthens the polynomial estimate of SEED8b. Its local Gaussian comparison supplies a witness, while the concentration step takes place under the original interacting Wilson field. A uniform estimate in each pinned exterior is unnecessary. We prove an exponentially likely bound on **averages of conditional errors**.

## Labels

**Conjectured** pending independent review. **Source-claims** for the deterministic cochain estimates, variation construction and Gaussian covariance of SEED8b, and for normalized face domination in R552ch with R428c K3a. Two author-side readers checked the conditional variation estimates, weighted exterior test and assignment argument. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R428c-wilson-jumps R552ch-wilson-seam SEED8-buffer SEED8b-growing SEED9-two-ended SEED41c-holonomy
do
    git show ef5eb32d1:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. A simultaneous conditional energy test

Use the ordinary periodic SU(2) Wilson measure on sides \(4s,8s,8s,8s\), with \(P_f=1-\operatorname{ReTr}U_f/2\). For **any** set of n distinct faces,
\[
                 E\exp\!\left(\tfrac{\beta}{2}\sum_f P_f\right)
                                  \le 2^{3n/2}.                   \tag{3}
\]
Indeed replace their normalized Wilson densities at \(\beta\) by the normalized ones at \(\beta/2\). Their multipliers decrease by R428c K3a §1. R552ch (1) bounds the modified integral by the homogeneous one. The factors left when undoing the normalizations are \(J(\beta/2)/J(\beta)\le2^{3/2}\) per face by SEED41c (2). Only parallel translates are needed below. In that case take any axis of the face as time. Each modified normalized step, with unchanged magnetic half weights, lies between zero and the homogeneous step in operator order. Its Schatten norm at exponent the number of time steps is at most the homogeneous one by eigenvalue monotonicity. Trace Hölder proves the same bound even for changes on many different steps.

Use the two independent original fields, denoted \(+,-\). Take any conditioning sigma-field \(\mathcal H\). For a given face offset f and N distinct translates \(f_r\) in a single copy define
\[
             B_f^\pm=\frac1N\sum_{r=1}^N E[\beta P_{f_r}^\pm
                                                         \mid\mathcal H].
\]
By conditional Jensen, (3) and Markov,
\[
       \Pr(B_f^\pm>6)\le
         \exp[-(3-\tfrac32\log 2)N].                              \tag{4}
\]
This estimate does not follow by applying unconditional one-face bounds separately to N conditional distributions.

### 2. Disjoint boxes and the conditional comparison

Use local time 0 at the positive time facet of any starting skin \(S_j\) with \(0\le j\le s-d\). The other facet is at time d. The side of the common spatial patch is at least s. Use exactly the fixed bump, coordinate frames, and two 12-face probes of SEED8b §§1–4. Specifically for \(t=0,d\) the only nonzero coefficients of \(h_t\) are
\[
           h_t(t,x)=R^{-1}(R^2 A_{\rm sp})^3\psi(x/R),
\]
with \(A_{\rm sp}\) the positive nearest-neighbor spatial Laplacian. In each patch use the root paths first in time and then in coordinate order. Let
\[
 F(f)=\sqrt\beta\,\operatorname{Im}(g_v U_f g_v^{-1}),\qquad
 V_t=\sum_f h_t(f) F(f),\qquad
 L_t=\int_{S^2}\cos(n\cdot V_t)\,d\sigma(n)
\]
with \(g_v\) the transport to the base v of f and \(\sigma\) uniform probability. As in SEED8b, the common initial temporal transport drops out on averaging n. Each L is a bounded function of its own skin orbit, including at the later time. Interior boxes used for estimates need not be observed.

Place N translated four-dimensional boxes of radius \(C_1 R^3\) at spatial grid centers in the common facet. Choose \(C_1\) and the grid spacing and margins large enough to contain the probes, the cochains below, all their incident faces, paths and sorting faces strictly inside each box, with no face touching two free boxes. The finite walk in SEED8b §2 takes at most \(R^3\) steps. All coordinate paths and their interchanges stay within the stated size. Increasing \(C_0\) in (1) ensures a lift and \(N\ge c_1(s/R^3)^3\). Free all links with anchors inside the boxes in both copies and condition on the remaining links, defining \(\mathcal H\) for (4). Conditional on this exterior the free patches are independent across centers and copies by the product of face weights.

Call the exterior good if \(B_f^\pm\le6\) for all translated face offsets in the enlarged patch needed in the estimates. There are at most \(C R^{12}\) offsets, so by (4) the exceptional probability is at most
\[
                C R^{12}\exp[-(3-\tfrac32\log2)N].                 \tag{5}
\]
Section 3 removes the factor depending on R. For now use a good exterior. For a single copy write
\[
  \langle |X|\rangle_*=\frac1N\sum_r E_r|X_r|,\qquad
           \|X\|_{*,2}^2=\langle |X|^2\rangle_* ,
\]
where \(E_r\) is expectation in its conditional patch. The first moment in (4) gives \(\|U_f-1\|_{*,2}\le\sqrt{12/\beta}\) at every needed offset. In the following comparison it suffices more generally that these norms are at most \(D/\sqrt\beta\) with D an absolute constant.

Let H here denote the six components of the two vectors \(V_t\) within one patch. Write \(C_{ab}=(\Pi h_a,h_b)\), with color components included and \(\Pi\) the infinite-lattice curl projection of SEED8b. For \(|\xi|\le 2\), the claim is
\[
 \frac1N\sum_r\left|
       E_r e^{i\xi\cdot H}-e^{-\xi^{\mathsf T}C\xi/2}
          \right|\le C_2(R^{-1/2}+R^5/\sqrt\beta).                 \tag{6}
\]
The absolute values must be **inside** the spatial average.

Here are the details of the conditional use of SEED8b. For each component use its deterministic decomposition \(h=d_1v+d_2^*w+e\) from (3) there. The error obeys \(\|e\|_1\le C/R\), and
\[
 \sum_x(1+|x|^2/R^2)(|v(x)|+|w(x)|)\le C R^3.
\]
Each shifted face norm is taken in the same probability space that first chooses a uniform patch and then its conditional field. A link in the root frame at offset x is within \(CD(1+|x|)/\sqrt\beta\) of identity in this second norm by the coordinate path interchanges. The first norm of \(d_2 F(x)\) is at most \(CD^2(1+|x|)^2/\sqrt\beta\), by canceling the linear curl and bounding each quadratic error by Cauchy–Schwarz. Also \(F(f)\) has second norm at most D. Consequently
\[
       \langle|F(h)-F(d_1v)|\rangle_*
             \le C(D/R+D^2 R^5/\sqrt\beta).
\]
For the divergence-free variation \(D_v\) of SEED8b §3, every differentiated link is free. Its path coefficient is independent of that link or gives a right derivative with independent coefficient. Haar integration by parts therefore holds **in each conditional patch**, including the pinned boundary action. With \(S=\sum_f P_f\), the two needed bounds are
\[
 \begin{split}
  \langle|\sqrt\beta D_v S-F(d_1v)|\rangle_* &\le CD^2 R^4/\sqrt\beta,\\
  \langle|\beta^{-1/2}D_v H_b-(d_1v,h_b)|\rangle_*
                                      &\le CD R^5/\sqrt\beta .
 \end{split}
\]
Indeed in the variation of the action the direct incidence error has second norm at most \(CD(1+|x|)/\sqrt\beta\) and multiplies a scaled face of second norm at most D. The change of frame drops out of the action. For the test variation the direct term uses also \(\|h_b\|_\infty\le C/R\). The frame commutators cost at most \(CD\|v\|_1\|h_b\|_1/\sqrt\beta\) since each path uses a given link at most once. These estimates use only first and second norms in the common mixture of patches.

The deterministic covariance substitution costs \(CR^{-1/2}\) by \(\|e\|_2\|h_b\|_2\). For each r apply the conditional identity to the exponential at \(t\xi,\ 0\le t\le1\). Its scalar derivative in t equals \(-t(\xi^{\mathsf T}C\xi)\) times the conditional characteristic function plus a residual. The average of the **absolute** residuals is bounded by the right side of (6), by the preceding estimates and the unit modulus. Integrate each equation separately, using the common homogeneous propagator of modulus at most one, then average absolute errors. This proves (6) without assuming typicality of every individual patch.

### 3. One budget over offsets

To obtain (2) uniformly, replace the good event of §2 by a single weighted test per copy. More explicitly, there exist deterministic nonnegative weights \(w_f\) of sum one, depending on the test geometry, for which the left side of (6) at **every** exterior is bounded by
\[
        C_3(R^{-1/2}+R^5/\sqrt\beta)\big(1+\sum_f w_f B_f^\pm\big).
                                                                    \tag{7}
\]
To verify this, perform the same triangle bounds before taking a norm. Use \(a_f=\sqrt{\beta P_f}\). A transported link deviation is bounded pointwise by \(\sqrt{2/\beta}\sum a_f\) along its interchanges, counted with multiplicity. A scaled face deviation is \(\sqrt2 a_f\). Products left in the curl remainder and in the direct action error use only two deviations, since all unused group factors have norm one. Frame commutators use one. Therefore the averaged absolute residual bound is obtained by averaging a polynomial in the \(a_f\) of degree at most two with nonnegative deterministic coefficients. Include the deterministic covariance error as a constant and take \(|t|\le1,\ |\xi|\le2\) in its coefficients, summing over the six components. All coefficients are independent of r. The sum of coefficients is at most \(C(R^{-1/2}+R^5/\sqrt\beta)\), by the identical counts of path lengths and cochain norms in §2 with every \(a_f\) replaced by one. In particular the quadratic curl term sums \(\sum_x |w(x)|(1+|x|)^2/\sqrt\beta\), and the term containing e costs \(O(1/R)\). Apply \(a_f a_g\le(a_f^2+a_g^2)/2\) and \(a_f\le(1+a_f^2)/2\), then normalize the nonconstant weights, using an arbitrary probability vector if their sum vanishes. This proves (7).

By convexity of the exponential and the moment preceding (4),
\[
 E\exp\!\left(\tfrac N2\sum_f w_f B_f^\pm\right)
      \le\sum_f w_f E\exp(N B_f^\pm/2)\le 2^{3N/2}.
\]
Thus the two weighted sums are at most 6 except on probability \(2e^{-(3-\frac32\log2)N}\). On this event we have the conclusion of (6), with a changed constant. No factor counting the offsets, no high conditional moment and no independence of the offsets are required.

### 4. Predicting the assignment under the same exterior

Use
\[
 Z_r=(L_{0,+}-L_{0,-})(L_{d,+}-L_{d,-})
\]
at each center. In the single-patch Gaussian reference of SEED8b §4, the covariance of \(L_0,L_d\) in one copy is
\[
 e^{-c_R(0)}\left(\sinh(c_R(d))/c_R(d)-1\right)\ge b_*>0
\]
uniformly for large \(R,\ d\le R\), by SEED8b (8). For two independent such copies \(E Z_r\ge2b_*\).

On the weighted good event the average of the conditional means \(E[Z_r\mid\mathcal H]\) differs from that reference average by at most \(C_4(R^{-1/2}+R^5/\sqrt\beta)\). Indeed the conditional expectations of the same-copy products and single observables use cosines at \(|\xi|\le2\), averaged over unit color directions. The two cross-copy terms factor **conditionally**, and the error of a product of quantities of modulus at most one is at most the sum of the two errors. This is why (6) was needed with absolute values inside. By increasing \(R_0,C_0\) in (1) the average conditional mean is at least \(b_*\).

Given the exterior the \(Z_r\in[-4,4]\) are independent. The exponential bound for independent bounded variables gives
\[
  \Pr\{\textstyle\sum_r Z_r\le0\}
       \le 2e^{-(3-\frac32\log2)N}+\exp(-N b_*^2/32).              \tag{8}
\]
For instance a bounded variable of range eight has tilted variance at most 16, giving the log moment bound \(8t^2\) after centering. Apply this in the conditional product and optimize. Interchanging either end negates the statistic. This exchange is applied to the unconditioned pair law after (8). No swap symmetry at a fixed exterior is asserted. Testing by its sign therefore bounds the overlap of the original and exchanged laws by at most twice (8). This proves (2). Since the test uses only the corresponding orbits, its error is the same with raw readings or with larger retained regions containing these readings.

### 5. What fails for actual compatible odds

Use any fixed partition of \([i,l]\subset[0,s]\) into m positive integer strides of size at most R. On each stride take the genuine joint marginal of its two skin orbits under one copy of this same Wilson field. Let \(a\) denote the density for two independent ordered copies, \(a'\) the density after exchanging their later readings, and \(\theta=(a-a')/(a+a')\). Use the two-copy product of the orbit marginals as reference. By exchange symmetry,
\[
        E_a(1-\theta^2)=2\int\frac{aa'}{a+a'}
                           \le 2\int\min(a,a').
\]
The same relation holds on raw skins. The orbit transition is the product of the projected steps by SEED41 §1. Thus these are the actual orientation increments in the corresponding unordered-pair calculation. Sampling one pair of fields for all strides and using \(1-\prod t_j\le\sum(1-t_j)\) on \([0,1]\) gives
\[
       1-E\prod_{j=1}^m\theta_j^2
                \le C m\exp[-c(s/R^3)^3].                         \tag{9}
\]
No independence between strides was used. In particular with \(i=0,\ l=s\), the left side for the exact adjacent odds tends to zero for any sufficiently large fixed \(\beta\) or any \(\beta\to\infty\), by taking a fixed R. SEED41c (11) has an even larger upper statistic, so it cannot certify the required smallness along that schedule. More generally this holds throughout (1) if \((s/R^3)^3/\log s\to\infty\), for m at most s.

The same concentration has a distinct one-stride implication. For the binary experiment of SEED12 on **that short stride**, the two-copy triangular discrimination \(D=E_a\theta^2\) satisfies \(D\le2G-G^2\) by the conditional inequality SEED8 (5) and Jensen. Hence \(G\ge1-\sqrt{1-D}\) there. One cannot apply this lower bound to the end-to-end experiment using the product of the stride statistics. Revealing intermediate unordered pairs changes the information available for the final prediction.

## Not done / not checked

**GAP:** The estimates concern subdivisions with short steps. They leave the signed middle integration of SEED41 (5) open and do not bound the required long-stride prediction at separation comparable to \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\). The conditions are finite and can be tested before the ordered cutoff and outer returns. No change in the physical family and no continuum conclusion are made.

## Resume here

At physical separation the loop evidence that labels a microscopic pair can be integrated out. Seek a bound on the signed overlap of the two halves of the actual transfer, retaining only the end-event subtraction of SEED41 (6). Summing local assignment errors after disclosing the intermediate pairs cannot establish that bound.
