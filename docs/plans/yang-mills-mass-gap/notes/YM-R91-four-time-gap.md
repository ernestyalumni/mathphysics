# YM-R91. A four-time test for a local vacuum spectral gap

## Result

Fix a physical time step $\tau>0$, let $X=e^{-\tau H}$ in a continuum vacuum representation with $H\ge0$, and fix $0<q<1$. A four-time inequality for a dense complex family of vacuum word vectors is equivalent to excluding the entire energy interval $(0,-\log(q)/\tau)$. It makes no assumption on the dimension of the zero-energy space. A positive time shift removes coincident insertions in establishing the criterion.

For finite periodic transfers, the same four-term expression has a backward-propagating contribution with a definite nonpositive sign. Its absolute size is bounded by a positive-time norm times a factor of order the inverse square of the unused time extent, independently of the number of states. This identifies a local Wilson estimate that would suffice for the gap without requiring global periodic purity. The required common bound for all words on the actual continuum trajectory is open.

## Labels

**Kernel-checked.** In the pinned Lean 4.32.0 Docker image, all ten declarations in FourTime.lean passed the kernel and the axiom whitelist. The declarations `YMFourTime.spectrum_criterion`, `YMFourTime.tilted_spectrum_criterion`, `YMFourTime.operator_stencil` and `YMFourTime.dense_criterion` give the abstract bounded-operator results. The other six establish scalar forward and reverse identities, sign relations, and one step of a log-convex ratio propagation. Their exact standard axiom reports are in kernel.txt. The finite thermal trace expansion, the ordered-limit application and the late-time diagonal argument are paper derivations; the uniform Wilson inequality is open.

**Reproduced.** The asymmetric periodic formula, the sign of the backward term, an explicit failure of a diagonal-only test and the inverse-square example were recomputed exactly. Independent mathematical review is requested.

## Evidence

### 1. The operator and correlation criteria

For a word vector $v$ write $C_v(j)=\langle v,X^j v\rangle$. For a fixed integer $s\ge0$ define
$$
 L_{q,s}(v)=q C_v(s)-(2q+1)C_v(s+1)+(q+2)C_v(s+2)-C_v(s+3).
$$
The coefficients come from $p_q(x)=(q-x)(1-x)^2$. Therefore $L_{q,s}(v)=\langle v,X^s p_q(X)v\rangle$. The form is continuous on the Hilbert space; nonnegativity on a dense family implies nonnegativity for every vector. A dense complex linear span of smeared words suffices when every finite complex combination is tested. Equivalently, for each finite list require that the matrix of polarized forms is positive semidefinite.

For $x\in[0,1]$, $x^s(q-x)(1-x)^2$ is strictly negative on $(q,1)$ and nonnegative elsewhere. At $s>0$ the additional zero $x=0$ is harmless, because it lies below $q$. The real continuous functional calculus gives equivalence of the form inequality to $\operatorname{spec}(X)\subset[0,q]\cup\{1\}$. The spectral theorem maps the open forbidden band to energies in $(0,-\log(q)/\tau)$. The endpoint energy is allowed. The filter annihilates every fixed vector of $X$. Vacuum uniqueness in a mixed theory or across continuum limits requires separate information. With an independent theorem that the only ground vectors are vacuum multiples, the energy exclusion holds for the vacuum-orthogonal Hilbert space in the usual sense.

An equivalent test with $D_v(s)=C_v(s)-2C_v(s+1)+C_v(s+2)$ is $D_v(s+1)\le qD_v(s)$. In the vacuum representation $D_v(s)=\|X^{s/2}(1-X)v\|^2$. Reflection positivity provides $D_v(s)\ge0$ and gives the upper ratio 1 for a contraction. Replacing 1 by a common constant strictly below 1 is the unresolved dynamical estimate. It is equivalent to the gap on the represented cyclic space. Any independent evidence for it must use information about the Wilson theory beyond spectral positivity.

**Related work.** YM-R08 describes the common-word and ordered-correlator matching requirements. YM-R14 passes suitable spectral-window statements between a mixed vacuum and phase reconstructions under its additional conditions. The kernel-checked centered one-step estimate in YM-R26, ChamberGap.lean, instead subtracts the scalar vacuum projection; it also controls the ground-line multiplicity. The present test uses time differences to eliminate the entire fixed space. The backward-term identity in section 2 is specific to the four-term polynomial.

### 2. Finite periodic Wilson data, including a non-self-adjoint word

For a positive finite-volume transfer $T$, let its eigenvalues be $\lambda_i$ counted with multiplicity, $Z_M=\sum_i\lambda_i^M$, and $p_i=\lambda_i^M/Z_M$. Here we take one chosen time step as a unit; it can be a positive integer power of a lattice time step. First take a bounded single-slice operator $A$. Write $A_{ji}=\langle j,A i\rangle$ and
$$
 C_M^A(k)=Z_M^{-1}\operatorname{Tr}(T^{M-k}A^*T^kA).
$$
This identity applies to the correctly placed operator and its adjoint. For a general OS word spanning several time slices, identification of the reflected insertion, treatment of its support and matching of time and normalization have to be shown before using this formula.

For each pair $\lambda_i>\lambda_j$ let $x=\lambda_j/\lambda_i$. Its forward weight is $p_i|A_{ji}|^2$ and its backward weight is $p_i|A_{ij}|^2$. Degenerate pairs give a time-constant contribution and the stencil cancels them, including off-diagonal matrix elements in degenerate eigenspaces. Let $1\le s$ and $M\ge s+4$ so no zero-to-zero convention at a contact is needed. Pairing the two orientations of the terms gives exactly
$$
 L^A_{q,s;M}=\sum_{\lambda_i>\lambda_j}p_i(1-x)^2
 \left[|A_{ji}|^2 x^s(q-x)-|A_{ij}|^2 x^{M-s-3}(1-qx)\right].
$$
This formula includes all transitions among excited states. Even after the wrap is controlled, those states may occur in the forward sum; interpreting the finite expression as a vacuum expectation requires the continuum matching premise. For bounded insertions the positive trace at each time is finite under the usual trace-class condition at $M$. At finite spin cutoff the expansion is finite; for a compact trace-class transfer the four nonnegative moment sums can be paired by finite cutoff and monotone limits. The bound below also applies when only the indicated finite positive-time expectation is uniformly bounded.

The second term is nonpositive. With $s_0\ge0$ and $r=M-s-3-s_0\ge1$, its magnitude is at most
$$
 C_M^{A^*}(s_0)\,\frac{4}{(r+2)^2}.
$$
Indeed $0\le1-qx\le1$, and $\sup_{0\le x\le1}x^r(1-x)^2=4r^r/(r+2)^{r+2}$. The remaining sum of backward weights with factor $x^{s_0}$ is bounded by the full positive adjoint correlator. For a uniformly bounded operator at $s_0=0$ one may use $\|A\|^2$. There is no factor for the rank of the transfer or the number of center sectors. If an estimated lattice period tends to infinity in lattice units but its extent in units of the fixed physical $\tau$ stays bounded, this error estimate does not vanish.

### 3. Exact implication to test along the cutoff and volume limits

Use a common $\tau,q,s$ and the same ordered limits as the reconstruction. For every finite complex word combination representing a dense set, verify convergence of the four separated periodic correlators to $C_v(s+j)$ in a single continuum hierarchy, with matching one- and multi-slice conventions. It suffices to establish
$$
 \liminf_{\mathrm{ordered}} L^A_{q,s;M}\ \ge 0
$$
for each such combination, in the sense appropriate to those same limits. More concretely, a cutoff-then-volume lower error tending to zero in those limits suffices. The convergence of the four moments already identifies their finite linear combination. The wrap estimate offers a second way to approach the inequality by proving suitable lower bounds for forward differences and bounding the adjoint correlator; it supplies neither ordered convergence nor those lower bounds. This route does not assume that probability is concentrated on a unique global finite-volume ground state.

A check that avoids complex polarization can instead test arbitrarily late differences on each individual member of a spanning family. For the positive measure $(1-x)^2\,d\mu_v(x)$, the ratios of successive moments are nondecreasing, by Cauchy–Schwarz, and approach the top of its support when the measure has positive mass above zero. The latter follows from the $s$th-root limit for moments and monotonicity of their ratios. A common upper bound $q$ on an unbounded sequence of moment ratios for each spanning vector would force its spectral projection in $(q,1)$ to vanish. Linearity and density of the span then finish. This version needs new control at arbitrarily large physical times.

### 4. One late periodic inequality per generating word

There is a stronger diagonal version of the late-difference test. It uses raw periodic traces, including transitions in both directions. In the interior of the time circle the finite periodic differences $D_M^A(j)=C_M^A(j)-2C_M^A(j+1)+C_M^A(j+2)$ are moments of a positive measure on $[0,\infty)$: each ordered pair carries weight $p_i|A_{ji}|^2(1-y)^2$ at $y=\lambda_j/\lambda_i$. For injective transfer this is immediate; interior powers kill the zero-eigenvalue terms when a transfer has a kernel. The moment representation is only used at finite orders where the corresponding traces exist. In particular it is unnecessary to replace all finite thermal ratios $y$ by numbers below one. Cauchy–Schwarz gives $D(j+1)^2\le D(j)D(j+2)$. Hence a relative upper inequality $D(k+1)\le(q+\epsilon)D(k)$ at one late admissible time implies the same inequality at every earlier positive index. If a positive-index moment is zero, the measure on $(0,\infty)$ is zero and the earlier positive-index inequalities are automatic.

Suppose for each member of a spanning word family that the ordinary fixed-order moments converge in the required common reconstruction. Allow its tested time $k$ to depend on the cutoff, volume and word, with $k$ eventually larger than each fixed index in the same limit and $\limsup\epsilon\le0$. A bound as above passes to every fixed limiting difference by positive log convexity and fixed-order convergence. The moment-ratio argument in section 3 then removes the window for each spanning vector, hence for the closed span. This diagonal sufficient condition needs one late inequality per word at each box. It does not assume convergence of a correlator at a moving time or small total thermal population. If the construction uses cutoff followed by volume, one needs the corresponding eventual quantifiers for both limits, or an independently justified common diagonal. Comparisons observed only on different, uncoordinated subsequences do not automatically produce a common hierarchy.

A late *absolute* error tending to zero does not suffice. For a single state at $q<x_0<1$, $D(k+1)-qD(k)=(x_0-q)(1-x_0)^2 x_0^k$ tends to zero while the forbidden state remains. Small absolute numbers in a Monte Carlo tail cannot replace a uniform relative bound.

### 5. Tests that expose false inferences

- On a two-mode excited space take $X=\operatorname{diag}(4/5,1/5)$ and $q=1/2$. The vectors $(1,1)$ and $(1,-1)$ individually have positive four-time forms at $s=0$, each $9/50$. Their sum isolates the slow mode and gives $-6/125$. A fixed-time test on basis diagonals can miss a negative eigenvalue.
- In a two-state system with precisely the target gap, spectrum $\{1,1/5\}$, let $A$ exchange the two states and $q=1/5$. The forward term vanishes. At $M=9,s=2$ the finite periodic value equals $-320/325521$ solely from the backward term. This gives a false indication of gap failure if the wrap is ignored.
- The measure $(1-x)\,dx$ on $[0,1]$ has $C(s)=1/[(s+1)(s+2)]$. It has no gap near $x=1$, even though it has inverse-square decay. Its exact difference ratio is $(s+1)/(s+5)$, tending to one. A power-law bound on ordinary correlators does not provide the desired strict uniform estimate.
- A local algebra that acts only within an invariant sector of a finite transfer can miss states in other sectors. Density must concern the Hilbert space for which the gap is claimed. A few local plaquette sources at one volume cannot establish that density or the full continuum estimate.

### Reproduction

The source and evidence are in the YM-R91 evidence directory. Run the standalone exact period checks with Python and the abstract proof in the pinned offline Lean container using the supplied check script and a compiled Mathlib packages directory. The physical reconstruction, the trace expansion, the error bound and its application to an actual Wilson trajectory are paper arguments as specified above.

## Not done / not checked

No common strict $q$ for all the needed four-dimensional Wilson words has been obtained. A finite sample of matrices, a particular glueball mass fit, and a finite-group calculation cannot fill this input. The proof concerns a specified vacuum representation. Identifying the actual common dense Wilson family at the required normalization, and addressing phase or cross-hierarchy uniqueness where needed, are distinct tasks.

## Resume here

Find a Wilson-specific coercive estimate for $D_v(s)-D_v(s+1)$ relative to $D_v(s)$ for the full relevant span. The finite local matrices in YM-R92 are a targeted falsification test and can expose invisible modes. The remaining construction work is to match these time-separated linear combinations to the pinned continuum hierarchy before applying the abstract operator theorem.
