Referee report by kimi-k3.1-pro (hosted model), December 24, 2026 (UTC). Prompt: referee-prompt.txt. Unedited; the output limit cut it off.

Response was truncated: the model reached its output token limit.
The fatal error is in **Lemma 5**: the tabulated Gaussian costs are incompatible with a single low-momentum mode. This invalidates the numerical seed conclusion in Corollary 4, the seed budgets in Theorem 6, and the gap claimed in the Result.

### 1. Theorem 1 — **Correct; one wording repair in the Result**

For \(|Y|<n\), lift a spanning tree. If an adjacency were lost, the tree path together with that edge would give a closed winding walk of length at most \(|Y|<n\), impossible. Conversely, a connected set of \(m<n\) sites in \(\mathbb Z^4\) has graph diameter at most \(m-1\), so its projection is injective and creates no new adjacencies. Thus the asserted correspondence holds.

Writing \(c_X\) as a sum over sites with weights \(1/|Y|\), the small-polymer error is at most \(A|X|e^{-\kappa n}\) by (H1). For \(|Y|\ge n\), (H2) gives
\[
\sum_{Y\ni x,\ |Y|\ge n}|\phi_X(Y)|
\le e^{-\kappa n}\sum_{Y\ni x}|\phi_X(Y)|e^{\kappa|Y|}
\le A e^{-\kappa n}.
\]
Hence
\[
|c_X-|X|f_n|\le 2A|X|e^{-\kappa n}.
\]
Since \(|D|=2|B|\) and \(f_n\) is common, this yields \(4A|D|e^{-\kappa n}\); the sign comparison similarly gives \(4A|X|e^{-\kappa n}\).

For the levels, the sum is bounded by
\[
144A\sum_{i\ge1}(L^iM)^4e^{-\kappa L^iM}.
\]
The ratio of successive terms is at most \(16e^{-8}<1/180\), so the sum is at most
\[
144\frac{180}{179}A(LM)^4e^{-\kappa LM}
<150A(LM)^4e^{-\kappa LM}.
\]
At \(A=\kappa=1\), \(LM=22\), this is approximately \(0.00963\).

In the Result, “sets that do not wind” should read “sets with fewer than \(n\) sites”; nonwinding alone does not give the required estimate.

### 2. Lemma 2 — **Correct**

For a contraction through \(N\) distinct plaquettes, the holonomy error is at most
\[
\sum_i|1-\epsilon_{p_i}U_{p_i}|\le \sqrt N\,\delta .
\]
The comb-tree contractions give the stated linear and quadratic counts; the top-link contractions use interior plaquettes and avoid the twisted stacks, while a commutator contraction uses at most \(\Lambda^2\) plaquettes and sees precisely its intended twist. Since \(\Lambda\ge2\),
\[
\sqrt{3\Lambda}\le1.2248\Lambda,\qquad
\sqrt{3\Lambda+3\Lambda^2}\le2.1214\Lambda .
\]

For a unit-quaternion commutator \(Q\), write
\[
a_0(Q)=1-2c^2,\qquad c=|\omega_\mu\times\omega_\nu|.
\]
Then
\[
|Q+1|^2=4(1-c^2),\qquad |Q-1|^2=4c^2.
\]
Thus \(z=-1\) gives \(c^2\ge1-\eta^2/4\), and \(z=+1\) gives \(c\le\eta/2\). For \(\eta\le1/2\), these yield the stated \(.51,.52,.67,.85,.87\) estimates (the last follows using the unrounded preceding bounds).

In class b,
\[
|\omega_1\times\omega_2|\ge .968,\qquad
|\omega_1||\omega_2|\le(.85\cdot\tfrac12)^2<.19,
\]
a contradiction. Therefore \(\eta>1/2\), proving the class-b bound. In class a, small \(\eta\) actually gives the stronger \(S_a\ge D^2/(18\Lambda^2)\); large \(\eta\) and \(D\le2\) give the stated \(32\)-denominator bound.

### 3. Theorem 3 — **Correct, with the gauge/measure normalizations made explicit**

The pair parametrization is correct. The two \(S^3\) Haar measures give
\[
\cos^2a\,da\,d\Omega_3,\qquad
\cos^2b\cos c\,db\,dc\,d\phi ,
\]
because \(d\Omega(m)=\cos c\,dc\,d\phi\) after the azimuthal rotation. Since
\[
\int\cos^2a\,da=\frac\pi2,\qquad
\int_{-\pi/2}^{\pi/2}\cos c\,dc=2,
\]
the reduced normalization \(2/\pi^2\) is consistent; the rotation factor is independent of \(w\). The \(y\)-chart Haar density is \((1-|y|^2)^{-1/2}\), which gives the stated local \(\log J\) estimate.

There are \(9V\) coordinates after removing the global rotation. From \(|w|_{\max}\le1.12D\) and Lemma 2,
\[
S\ge c_0S_a\ge \frac{c_0|w|_{\max}^2}{41\Lambda^2}
\ge \lambda |w|^2,\qquad
\lambda=\frac{c_0}{369V\Lambda^2}.
\]
The quadratic lower bound for \(H\) follows by taking \(w\to0\) in (A2).

The remaining choices are consistent:
\[
r^2=C\,V\Lambda^2\frac{\log t}{t},\qquad
\epsilon=\frac{Cr+2/t}{\lambda}
=O\!\left(V^{3/2}\Lambda^3\sqrt{\frac{\log t}{t}}\right).
\]
The far integral is \(O(e^vt^{-V}G_X)\), and the Gaussian tail satisfies
\[
P\le18V e^{-\lambda tr^2}\le18Vt^{-2}.
\]
Multiplying \(\epsilon\) by \(9V/2\) explains the \(V^{5/2}\Lambda^3\) in \(E\). The class-b ratio then follows from
\[
\int\rho_b\le e^{v-c_0t/(8\Lambda^2)}
\]
and the Gaussian lower bound for \(\int\rho_a\). Implicitly, \(r\le1/2\) also ensures that the near ball lies in \(D<1\); this and \(\epsilon<1\) follow from \(E\le1\) with \(C_*\) large.

### 4. Corollary 4 — **The analytic steps are correct, but the corollary as stated is wrong**

Here \(V\le36l^4\) and \(\Lambda=6l\), so
\[
E=O\!\left(l^{13}\sqrt{\frac{\log\beta}{\beta}}\right).
\]
Thus \(\beta\ge Cl^{27}\), with \(C\) large, makes \(3E+6/\beta\) arbitrarily small uniformly in \(l\ge2\). The power \(
