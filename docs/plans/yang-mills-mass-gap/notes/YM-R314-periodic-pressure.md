# YM-R314 | A periodic Wilson pressure comparison on larger boxes

## Result

Use the ordinary fundamental \(SU(2)\) Wilson integral on a periodic four-dimensional rectangular lattice of integer lengths \(b\le N_i\le2b\), \(b\ge3\), with \(W=\prod_i N_i\). Use probability Haar, link and face variables in unit quaternions and
\[
 S=\sum_f(1-\operatorname{Re} U_f),\qquad
 I_N(t)=\int e^{-tS},\quad j(t)=\int e^{-t(1-\operatorname{Re}g)}\,dg,
            \quad Z_N(t)=I_N(t)/j(t)^{3W}.
\]
Here the real part is half the fundamental trace. Write \(D_N\) for the product of all nonzero eigenvalues of the ordinary scalar lattice Laplacian on this torus. The proposed estimate has absolute constants in both comparisons:
\[
 \boxed{\quad
 t\ge A b^4\log(2b)\quad\Longrightarrow\quad
       Z_N(t)\asymp W^{3/2}t^{3/2}D_N^{-3}\log t .
 \quad}                                                            \tag{1}
\]
Take the absolute \(A\) sufficiently large. For \(B=(b,2b,2b,2b)\), \(C=(2b,2b,2b,2b)\), this gives on the same range
\[
       K_b(t)=2\log Z_B(t)-\log Z_C(t)
                       =\tfrac32\log t+\log\log t+O(1).             \tag{2}
\]
Thus the cost in this comparison is large. The gain over YM-R162 is the range of box widths. That note obtains a sharper constant and an insertion on its smaller range. No derivative is deduced from (1).

For any time length \(h\) and spatial sides \(2n\) let \(K(h;n,t)\) compare two copies at length \(h\) with one at length \(2h\), keeping the same spatial torus. For some absolute \(c_0>0\) take \(b(t)=\lfloor c_0(t/\log t)^{1/4}\rfloor\). At large \(t\), for **all** integers \(h,n\ge b(t)\), (2) and YM-R165 (1) give
\[
       0\le \frac{K(h;n,t)}{(2n)^3}
                  \le C\,\frac{(\log t)^{7/4}}{t^{3/4}} .           \tag{3}
\]
In particular this is an estimate on a density for the ordinary, unsmoothed Wilson input even at \(t\asymp\log M,\ h=n=LM\). Multiplying by \((2n)^3\) does not give an absolute smallness test on that family.

## Labels

**conjectured**. Paper argument using the flat Fourier formulas of YM-R162 Sections 1–3, the geometric interpolation of YM-R315, the transverse integral estimate of YM-R316 and the spatial comparison of YM-R165. This needs separate checks of the coverage, lower multiplicity, determinants and the uniform log error. No simulation, external proof claim or formal replay.

## Evidence

### 1. A large enough portion of the actual integral

At the stated scale we need a configuration in a small chart only with probability bounded away from zero under the very measure being integrated. Put \(\delta=\max_f |U_f-1|\). There is an absolute \(C_0\) with
\[
                  \Pr_t\{\delta\le C_0\sqrt{(\log t)/t}\}\ge 1/2 .  \tag{4}
\]
Here is a direct comparison including the spatial and temporal directions. Allocate one quarter of the price of each square to each incident four-dimensional unit cube and write \(M_c\) for a cube's sum. For any single cube, repeating a half reduction of its coefficients yields
\[
            \log\mathbb E_t e^{t M_c/2}
                         \le W^{-1}\log[I_N(t/2)/I_N(t)] .
\]
For completeness allow cube coefficients \(\gamma_c\in[0,1/2]\) in the price \(\sum_c (1-\gamma_c)M_c\). Slice in any axis with plane coordinates all links transverse to that axis and product Haar. All cubes incident to a crossing face are in the same slab. With the crossing links fixed to identity the crossing factors are independent-coordinate positive kernels \(e^{-s(1-u\cdot v)}\) with \(s\ge0\), positive by the exponential tensor series. Restoring the crossing links acts by site rotations of the far plane. The product kernel commutes with the gauge projection because simultaneous site rotations preserve each comparison. Integrating the crossing links gives the positive projected kernel. Each cube's two groups of transverse face contributions to its two ends are translates of each other with identical coefficients. Thus the projected kernel has the same multiplication on each side and each slab gives a positive Hilbert–Schmidt operator. With \(l\ge3\) slabs, Schatten Hölder gives \(|{\rm Tr}\prod T_j|\le\prod\|T_j\|_l\), since each Hilbert–Schmidt kernel belongs to class \(l\). Positivity identifies \(\|T_j\|_l^l={\rm Tr}\,T_j^l\). Hence it bounds the patterned partition by the geometric mean of partitions with each whole slab repeated. Successive repetitions in the four axes, retaining earlier repetitions, give the displayed estimate after division by the constant-pattern partition. This works at arbitrary integral lengths here.

One may use the crude \(I_N(t/2)\le1\). Restrict all links to chord distance \(t^{-1/2}\) of identity in \(I_N(t)\), costing at most \(C W\log t\) in negative log probability, with \(tS\le48W\). Since a face belongs to such a cube with weight \(1/4\) and \(1-\operatorname{Re}U_f=|U_f-1|^2/2\), the individual exponential bound is \(\mathbb E_t e^{t|U_f-1|^2/16}\le t^C\). Use a union bound on \(6W\le C't\) faces for (4). By increasing \(A\), on the retained set
\[
                          \rho=b^2\delta
\]
is as small as any prescribed absolute constant. Indeed \(b^4(\log t)/t\) decreases above the stated threshold and is uniformly small there as \(A\) grows.

### 2. Coordinates and uniform norms

Use the chart of YM-R162 (3)
\[
 U_{x,i}=g_x\exp(v_{x,i}) A_i g_{x+i}^{-1},\quad
          A_i=\exp(a_i),\quad g_0=1,\quad |N_i a_i|<0.55\pi .       \tag{5}
\]
Here \(x+i\) means a unit positive step in direction \(i\). Write \(\nabla\) for all ordinary first differences on a periodic scalar or array field. The real imaginary-quaternion edge field \(v\) has mean zero per orientation and ordinary divergence zero. This translation-invariant slice has dimension \(q=9(W-1)\), by three colors and three transverse directions per nonzero Fourier frequency. Denote the Laplacian on this slice by \(D\). We work with ordinary counting norms, and the norm on the four constant coordinates is \(\sqrt W |a|\). Distances between four-tuples of Lie algebra elements use the Euclidean norm. Let \(\mathcal C\) be the set of collinear four-tuples, including zero. We will use
\[
           b\,{\rm dist}(a,\mathcal C)<\kappa,\qquad
                   \|\nabla v\|_2\le e,                             \tag{6}
\]
with fixed small \(\kappa,e>0\) chosen below. Nearest collinear tuples can be taken by projecting all entries onto one common line. Write \(\tilde a\) for the projection onto a minimizing common line. Use this same choice for (10) and (12). The coordinate angle bounds are preserved.

On each mean-zero field \(u\) we use
\[
        \|u\|_2\le C b\|\nabla u\|_2,\qquad
        \|u\|_4\le C\|\nabla u\|_2,\qquad
        \|u\|_\infty\le C\|\nabla u\|_2 .                            \tag{7}
\]
The first follows by Fourier expansion. For the second, a periodic scalar function \(f\) obeys
\(\|f\|_{4/3}\le C(\|\nabla f\|_1+b^{-1}\|f\|_1)\).
Indeed on each coordinate line \(|f|\) is bounded by the mean absolute value plus the sum of absolute successive differences. Call the four resulting line functions \(F_i(x_{\ne i})\). Sum the bound \(|f|^{4/3}\le\prod_i F_i^{1/3}\) by Hölder, obtaining at most \(\prod_i(\sum F_i)^{1/3}\). To see the last inequality, sum one coordinate at a time applying Hölder to the three factors depending on it, leaving the fourth outside that sum. Use \(f=|u|^3\) and Cauchy to bound the right side of the norm inequality by \(C\|u\|_4^2(\|\nabla u\|_2+b^{-1}\|u\|_2)\). Divide and use the first estimate. The last bound in (7) follows already by the counting fourth norm. Fixed-dimensional arrays follow componentwise.

### 3. Differential of the chart

Remove the two endpoint frames on each output and trivialize on the right. Let \(L_z\) denote the right-trivialized differential of the exponential at \(z\). The derivative, using gauge inputs \(g_x\exp(\xi_x)\), has entries
\[
 \xi_x-{\rm Ad}_{\exp(v_{x,i})A_i}\xi_{x+i}
       +L_{v_{x,i}}\dot v_{x,i}
       +{\rm Ad}_{\exp(v_{x,i})} L_{a_i}\dot a_i .                  \tag{8}
\]
For the determinant replace the pinned tangent \(\xi\) by its mean-zero part \(\eta\). The Jacobian for this change is \(W^{-3/2}\), since the Gram determinant in one color is that of \(I-\mathbf1\mathbf1^{\mathsf T}/W\) on \(W-1\) entries, equal to \(1/W\). The omitted constant is \(-\eta_0\). Its gauge contribution is simultaneous infinitesimal conjugation, absorbed by adding the commutators with this constant to \(\dot a,\dot v\). They belong to the required spaces. This is a triangular shear of determinant one. Thus the actual Jacobian \(J(a,v)\) in the metric of (5) is \(W^{-3/2}\) times the absolute determinant of (8) with a mean-zero gauge input. No norm estimate on the pinned inverse is needed.

For estimates only, give the latter gauge input the norm \(\|\nabla\eta\|_2\). The change of determinant by this metric is independent of \(a,v\) and cancels in all relative comparisons. Denote this preconditioned map by \(M(a,v)\), with the remaining norms \(\sqrt W|\dot a|,\|\dot v\|_2\) and ordinary output norm.

At \(\tilde a,0\) it has uniformly bounded norm and inverse. In fact for each nonzero ordinary Fourier frequency put \(z_i=1-\exp(2\pi{\rm i}k_i/N_i)\). On each color weight \(\sigma=0,\pm1\) about the common axis, set \(w_i=1-\exp({\rm i}(2\pi k_i/N_i+2\sigma\tilde\alpha_i))\), writing \(\tilde\alpha_i\) for the signed axial coordinate. By YM-R162 (5),
\[
              |z^*w|\ge c|z|^2,\qquad |w|\le C|z|.
\]
The gauge column is \(w/|z|\) and the remaining columns span \(z^\perp\) isometrically. The zero frequency consists of the four \(L_{\tilde a_i}\) with bounded inverses. One may check the lower bound from the real part of each \(\bar z_i w_i\). For \(k_i\ne0\) each endpoint distance of \(\pi k_i/N_i\) in \([0,\pi]\) retains at least \(0.45\) times its value after the shift by \(\sigma\tilde\alpha_i\). Use sine concavity and \(\cos\tilde\alpha_i\ge1/2\). These constants apply on the closed cap \(N_i|a_i|\le0.55\pi\), including during the continuation below.

Replacing \(\tilde a\) by \(a\) costs \(C b|a-\tilde a|\) in operator norm by the first estimate of (7). Replacing zero by \(v\) costs \(C\|\nabla v\|_2\). In particular, the change in the gauge part is bounded by \(C\|v\|_4\|\eta\|_4\) by Hölder, and the other parts use \(\|v\|_\infty\). Thus for \(\kappa,e\) small, \(M\) and its inverse are bounded by absolute constants, on the closed bounds as well. In the interior (5) is an open map by the inverse function theorem.

We also need the integrated size of the Jacobian correction:
\[
                  |\log J(a,v)-\log J(a,0)|\le C\|v\|_2^2 .         \tag{9}
\]
To check this, use \(M_s=M(a,sv)\), \(0\le s\le1\). Each scalar output row \(\alpha\) on an edge \(l\) has first and second derivative in this parameter bounded in row norm by \(C|v_l|\) and \(C|v_l|^2\), respectively. The evaluations of \(\eta\) have bounded norm by (7), and the other coordinate evaluations have norm at most one. All derivatives of the elementary factors needed here are uniformly bounded. Thus \(\|M_s'\|_{\rm HS}^2\le C\|v\|_2^2\). In the second log determinant derivative the trace of \((M_s'M_s^{-1})^2\) has this same absolute bound, while \(|{\rm Tr}(M_s''M_s^{-1})|\) is bounded by the sum of the second row bounds times the inverse norm. The first derivative at zero vanishes because the mean-zero version of the determinant is invariant under lattice translations. Its linear term at zero annihilates \(v\), whose translate average vanishes. This proves (9).

### 4. The action and the flat determinant

Let \(S_a(v)\) be the action in (5), independent of \(g\). Write \(S_0=S_a(0)\) and \(Q_a=S_a''(0)\) on the slice. We have
\[
 S_0=2W\sum_{i<j}|{\rm Im} A_i\times{\rm Im} A_j|^2,\qquad
            |a-\tilde a|^2\le C\sqrt{S_0/W}.                        \tag{10}
\]
The first identity follows from the commutator chord. The factors \(\sin |a_i|/|a_i|\) are uniformly bounded below. If the largest vector has squared length above the largest cross product, projecting onto its axis costs in each entry at most the square root of that cross product. Otherwise projection onto any line has that bound. Minimizing cannot increase the cost. Conversely \(\sqrt{S_0}\le C b|a-\tilde a|\) in the angle range by bilinearity and \(W\asymp b^4\).

Write \(\mathscr F_a(v)\) for the array of four-real-component face deviations from identity. The action is half its squared norm. At a collinear constant tuple the slice Hessian is the compression of the linear curl square to \(z^\perp\), with eigenvalues \(|w|^2, |w|^2, |z^*w|^2/|z|^2\) per nonzero frequency and color weight as in YM-R162 Section 2. In particular it is uniformly comparable to \(D\). For all constant tuples in the angle range, the Fourier block of \(Q_a\) and its first and second derivatives in the unscaled \(a\)'s have respective norm bounds
\[
                         C|z|^2,\quad C|z|,\quad C .                \tag{11}
\]
Indeed the symbol of the first face derivative at \(v=0\) is the ordinary curl at \(a=0\), of norm at most \(C|z|\). Its change is \(O(|a|)\) by the bounded incidence and smooth group operations, and its first two \(a\)-derivatives are bounded. At nonzero \(k\), \(|a|\le C/b\le C'|z|\). The extra Hessian term pairs the constant face deviation with the second face derivative. The deviation, its first derivative and its second derivative are \(O(|a|^2),O(|a|),O(1)\) respectively since the constant commutator has no linear term. This proves (11), including after compression, which is independent of \(a\). In particular \(Q_a\succeq cD\) throughout the segment from \(\tilde a\) to \(a\) for small \(\kappa\).

The following determinant estimate accounts for noncommuting constants:
\[
   \left|\log\left(
       \frac{J(a,0)}{\sqrt{\det Q_a}}\,
                W^{3/2}D_N^3\right)\right|
                    \le C+C W|a-\tilde a|^2 .                       \tag{12}
\]
At \(\tilde a\) this follows from YM-R162 (6)–(7). In each nonzero mode the ordinary, unpreconditioned gauge determinant is \(|z^*w|/|z|\). Dividing by the Hessian square root leaves \(|w|^{-2}\). The two twisted scalar products differ by bounded factors from \(D_N\), with the **ordinary zero index omitted** in each. The zero modes contribute bounded positive \(\operatorname{sinc}^2|\tilde a_i|\) factors. These statements use all Fourier modes with their real multiplicities, equivalently the determinant after complexifying the real operators.

For the change from \(\tilde a\) to \(a\), use (11) in the second derivative of \(\log\det Q_a\). The inverse bound \(C/|z|^2\) gives a cost \(C/|z|^2\) per mode for each second derivative. In the gauge determinant use (8) with \(v=0\). The preconditioned gauge column is divided by \(|z|\), so its first and second derivatives cost at most \(C/|z|\) and the inverse is bounded. This again gives a bound \(C'/|z|^2\) for the log determinant second derivative, with an additional bounded constant for the zero mode. The sum is \(O(W)\) by the four-dimensional frequency count. The first derivative in \(a-\tilde a\) vanishes separately for both log determinants. A common rotation about the axis of projection fixes the base tuple and preserves both determinants. The average of the transverse increment under these rotations is zero. Taylor's formula proves (12).

### 5. Convexity and continuation at small energy

In (6) the following holds uniformly throughout the ellipsoid in the slice:
\[
        S_a'(0)=0,\qquad
        S_a''(v)\succeq cD,\qquad
        S_a(v)\ge S_0+c'\|\nabla v\|_2^2.                            \tag{13}
\]
The derivative at zero vanishes on the slice by translation invariance. To check the Hessian comparison, for any slice tangent \(u\), (11) and the first face symbol there give
\[
 \begin{aligned}
  \|\mathscr F_a'(0)u\|_2 &\le C\|\nabla u\|_2,\\
  \|(\mathscr F_a'(v)-\mathscr F_a'(0))u\|_2
                             &\le C\|v\|_4\|u\|_4,\\
  \|\mathscr F_a''(v)[u,u]\|_2&\le C\|u\|_4^2 .
 \end{aligned}
\]
The last two estimates are sums of bounded local products by face incidence and Hölder. Thus \(\|\mathscr F_a(v)\|_2\le C(\kappa+e+e^2)\) by (10), (7) and integration from zero. The quadratic form of the Hessian is the squared norm of the first face derivative plus the pairing of the face deviation with its second derivative. Its change from zero is at most
\(C(\kappa+e+e^2)\|\nabla u\|_2^2\), by the same bounds for \(v\) and zero. Choose \(\kappa,e\) small independently of the periods and then use the lower bound on \(Q_a\). Integration gives (13).

Here is a coverage argument using only the first, geometric part of YM-R315. No assertion of a uniform inverse radius in the original pinned metric is required. Change signs on wrapping links where necessary so each of the four straight handles based at zero has angle at most \(\pi/2\). This operation preserves Haar and the action. By YM-R315 Section 1, after a based periodic gauge there is a path from the constant links \(A_i^0\), the principal \(N_i\)-th roots of those handles, to the signed field in that gauge. The path has every face chord at most \(12\delta\). In each direction the straight loops stay within \(C\rho\) of the corresponding handle. In particular their conjugacy angles are at most \(\pi/2+C'\rho\), since the angle is the round distance to identity and the round distance is bounded by \(\pi/2\) times the chord.

At the constant end use \(g=1,\ v=0\). The initial distance bound in (6) follows from (10) and \(S_0\le C W\delta^2\). Consider the set of path parameters where (5) holds with both inequalities of (6) strict. This set is relatively open by (8). In its closure one can take limits of parameters by compactness at each fixed lattice. On these closed bounds (13) still holds. Thus
\[
       S_0+c'\|\nabla v\|_2^2\le C W\delta^2\le C'\rho^2,\qquad
           b\,{\rm dist}(a,\mathcal C)\le C\sqrt{\rho}              \tag{14}
\]
by (10). The angle condition also improves. Average \(\sum_{\rm line}|v_{x,i}|\) over the \(W/N_i\) parallel lines in direction \(i\). Its mean is at most
\[
                   N_i W^{-1/4}\|v\|_4\le C\rho .
\]
On a line attaining at most that mean, its loop transport after removing the starting frame differs from \(A_i^{N_i}\) in round distance by at most the sum, by bi-invariance. On the closed cap the angle of \(A_i^{N_i}\) equals \(N_i|a_i|\). Hence \(N_i|a_i|\le\pi/2+C\rho<0.55\pi\) for small \(\rho\). Both bounds in (14) are likewise strict for sufficiently small \(\rho\). This proves relative closedness, hence coverage of the path. Undoing the based gauge keeps (5). The alternative direct chart argument in YM-R315 is not required.

### 6. Injectivity for the lower integral

It is enough to have injectivity within a single chart on (5)–(6) with the extra restriction \(\|v\|_2\le a_*\) for some fixed \(a_*>0\). No sign translations of this region are counted in the lower bound.

Suppose two triples \((g,a,v)\) and \((g',a',v')\) in that region have the same output. Put \(k_x=(g'_x)^{-1}g_x\). Then
\[
           k_x e^{v_{x,i}} A_i=e^{v'_{x,i}} A'_i k_{x+i},\qquad
      \|(k_x A_i-A'_i k_{x+i})_{x,i}\|_2\le 2a_* .                  \tag{15}
\]
We claim \(\|\nabla k\|_2\le C a_*\). In the Fourier mode with coordinate frequency \(2\pi j/N_i\), right multiply the linear difference in (15) by \(A_i^{-1}\). The map \(p\mapsto A'_i p A_i^{-1}\) is orthogonal on real quaternions with complex eigenangles of absolute value at most \(|a_i|+|a_i'|\le1.1\pi/N_i\). For instance left and right multiplications commute and their angles separately are the two signed quaternion angles. For \(j\ne0\bmod N_i\), each singular value of the difference is therefore at least a fixed multiple of \(|1-e^{2\pi{\rm i}j/N_i}|\), by distance from \(2\pi\mathbb Z\) and the sine bound. This holds separately for each direction and needs no common diagonalization. Sum and use Parseval.

Write \(\bar k\) for the arithmetic mean. By (7), \(\sup|k_x-\bar k|\le C a_*\), so for small \(a_*\), \(|\bar k|\ge1/2\). Set \(q_0=\bar k/|\bar k|\). Averaging the array in (15) gives \(|\bar k A_i-A_i'\bar k|\le2a_*/\sqrt W\). Divide by \(|\bar k|\) and use the Lipschitz principal logarithm on the cap to obtain
\[
                  \sqrt W\,|{\rm Ad}_{q_0}a-a'|\le C a_* .         \tag{16}
\]
We have \({\rm Re}(k_x q_0^{-1})\ge1-Ca_*>0\), and constant conjugation preserves the slice. Write \(k_x q_0^{-1}=P_x=\sqrt{1-|\eta_x|^2}+\eta_x\), with \(\eta_x\) imaginary. It has mean-zero imaginary part by the choice of \(q_0\), and \(\|\nabla\eta\|_2\le C a_*\). Thus in the following mean-zero local coordinates the same output is attained at
\[
   (\eta,{\rm Ad}_{q_0}a,{\rm Ad}_{q_0}v)
                         \quad\text{and}\quad(0,a',v').
\]
The map sends \((\eta,c,u)\) to \(P_x e^{u_{x,i}}\exp(c_i)P_{x+i}^{-1}\) in ambient real quaternions. Both points are within \(C a_*\) of \((0,a',0)\) in the norm
\(\|\nabla\eta\|_2+\sqrt W|c-a'|+\|u\|_2\).

We justify a uniform injectivity radius in **these** coordinates. The derivative at the center has a uniform lower bound by Section 3 with mean-zero input. On a ball of radius \(\epsilon\) the derivative as an ambient map differs from that at the center by \(C\epsilon\) in operator norm. For detail put \(B_{x,i}=\exp(u_{x,i})\exp(c_i)\). We have \(\|B-A'\|_2\le C\epsilon\) and \(\|P-1\|_\infty\le C\epsilon\) by (7). The \(u,c\) derivatives have the asserted bound by smoothness and the scaling of \(c\). For the gauge derivative put \(\zeta_x=P_x^{-1}\dot P_x\). Then
\[
  \|\zeta\|_\infty\le C\|\nabla\dot\eta\|_2,\qquad
  \|\nabla(\zeta-\dot\eta)\|_2
    \le C\big(\|\eta\|_\infty\|\nabla\dot\eta\|_2+
                      \|\nabla\eta\|_2\|\dot\eta\|_\infty\big).
\]
This is the product difference rule for a smooth matrix of \(\eta_x\) equal to identity at zero. Also \(\|\zeta-\dot\eta\|_2\le C\epsilon b\|\nabla\dot\eta\|_2\). With frames stripped the variation equals \(\zeta_x B_{x,i}-B_{x,i}\zeta_{x+i}\). Replacing \(B\) by \(A'\) costs at most \(2\|\zeta\|_\infty\|B-A'\|_2\). Replacing \(\zeta\) by \(\dot\eta\) then costs a first difference plus \(C/b\) times the second norm of their difference, because \(|A'_i-1|\le C/b\). Restoring the two frames incurs at most another \(C\epsilon\|\nabla\dot\eta\|_2\). This proves the asserted operator bound. Integrate the derivative along chords in this ball. A uniform lower Lipschitz bound follows for sufficiently small \(\epsilon\).

Taking \(a_*\) small in this fixed radius forces the two points to agree. In particular \(k_x=q_0\) for every \(x\), and pinning gives \(q_0=1\). This proves the required injectivity. The gauge difference was estimated with both constant tuples present, without a small unscaled total length assumption on the constants repeated over the sites.

### 7. Integration over the chart

Set \(h_0=(2\pi^2)^{-1}\), the Haar density on one unit three-sphere relative to metric volume. In (5) the \(4W\) output Haar densities and \(W-1\) gauge Haar densities in the parameter integral leave \(h_0^{3W+1}\). The common constant coordinates give \(W^6\,da\) where \(da\) denotes ordinary twelve-dimensional Lebesgue volume. The determinant \(J\) already accounts for the pin. Write \(\mathcal A\) for the allowed tuples \(a\) in (5)–(6).

Use the upper domain \(\mathcal B=\{\|\nabla v\|_2\le e\}\) and the lower domain \(\mathcal B\cap\{\|v\|_2\le a_*\}\) of Section 6. Integration of the chart density over the latter and \(\mathcal A\) gives a lower bound on \(I_N\). Integration over the former and \(\mathcal A\) gives an upper bound up to a factor of 32. Indeed the set in (4) is covered by at most sixteen sign translates of the image and has at least half the probability. Change of variables with an absolute Jacobian counts every image point with its multiplicity. Equivalently cover the regular parameter domain by countably many injective coordinate neighborhoods and partition it into measurable pieces inside these neighborhoods. The strict interior suffices for the upper cover and the boundaries of the ellipsoids have zero parameter volume.

At each fixed \(a\in\mathcal A\) apply YM-R316 (2) with action \(S_a\) and the two bounds (9) for the extra factor \(J(a,v)/J(a,0)\). Its hypotheses follow from (13), the bounded incidence of plaquettes and the bounded derivatives of the elementary group maps on the given coordinates. In particular the slice is the **same ordinary linear space** for every \(a\). Both the domain and the interpolated action at fixed \(a\) are translation invariant. The Jacobian need not be included in that interpolation. The absolute log errors are bounded since \(W\log(2b)/t\le C/A\). The integrals at \(a\) are therefore bounded above and below in their respective domains by constant multiples of
\[
            e^{-tS_0}(2\pi/t)^{q/2}\,
                     \frac{J(a,0)}{\sqrt{\det Q_a}} .               \tag{17}
\]
In (12), \(W|a-\tilde a|^2\le C\sqrt{W S_0}\). For an upper bound absorb \(C\sqrt{W S_0}\le t S_0/2+C' W/t\). For the lower bound we will restrict to \(tS_0\le C\), where the same determinant error is bounded.

Here is the remaining angular integration. In
\(y_i=W^{1/4}{\rm Im}\, A_i\), the measure \(da\) is comparable to \(W^{-3}\,dy\) by the angle caps, and \(S_0=2\sum_{i<j}|y_i\times y_j|^2\). The angular region lies in a fixed ball. Up to four choices, one vector has largest length \(R=|y_1|\). For the other three vectors take components parallel and perpendicular to the first. The upper integral of \(e^{-t S_0/2}\) in \(dy\) is bounded by
\[
        C\int_0^C R^2
              \left[R\min\{R^2,(t R^2)^{-1}\}\right]^3\,dR
                 \le C' t^{-3}\log t .                             \tag{18}
\]
Split at \(R=t^{-1/4}\). The \(R^{-1}\) power above this radius supplies the logarithm. For a lower bound take \(2t^{-1/4}\le R\le c_1\) with small fixed \(c_1>0\), each of the three parallel components of absolute value at most \(R/2\) and each perpendicular vector of length at most \(c_1/(\sqrt t R)\). All cross products are \(O(t^{-1/2})\). The small upper radius keeps the angles inside the strict caps, and (10) gives \(b\,{\rm dist}(a,\mathcal C)\le C t^{-1/4}\) on this set. Thus it belongs to \(\mathcal A\) for sufficiently large \(t\), with \(tS_0\) bounded. Its volume is at least \(c_2 t^{-3}\log t\) by the same radial integral. This proves both comparisons for the angular factor.

Combining the powers in (12), (17) and (18) now gives
\[
 I_N(t)\asymp
  h_0^{3W+1}W^{6-3/2-3} (2\pi/t)^{9(W-1)/2}
                     D_N^{-3} t^{-3}\log t .
\]
Finally \(j(t)=h_0(2\pi/t)^{3/2}(1+O(t^{-1}))\) by the radial Haar integral of YM-R162 Section 7. Raising the error factor to \(3W\) costs \(O(W/t)\) in log. The remaining powers after normalization are \(W^{3/2}t^{9/2-3}\), giving (1).

### 8. The strip and the spatial comparison

For the strip \(B\) and cube \(C\), the scalar products satisfy
\[
   \frac{D_C}{D_B^2}
     =\frac4{b^2}\prod_{k\ne0}\coth^2(b\omega_k/2),
       \qquad
   \cosh\omega_k=1+2\sum_{i=1}^3\sin^2\!\left(\frac{\pi k_i}{2b}\right)
\]
over nonzero spatial frequencies of side \(2b\). This is the periodic and antiperiodic factorization of YM-R162 Section 7. At zero spatial frequency the time products with the one constant omitted are \(b^2\) for \(B\) and \((2b)^2\) for \(C\), giving the displayed \(4/b^2\). For the remaining frequencies \(b\omega_k\ge c|k|\) on centered representatives, so the log product is uniformly bounded by summing the exponential tail. Thus the \(D_N\) contribution to \(2\log Z_B-\log Z_C\) is \(-6\log b+O(1)\). The \(W\) factors with \(W_B=8b^4,\ W_C=2W_B\) give \(6\log b+O(1)\). This proves (2).

Choose \(c_0\) so \(A b(t)^4\log(2b(t))\le t\) eventually. The bulk normalization by \(j(t)^{3W}\) cancels exactly in both doubled-time differences. Thus the same \(K\) is obtained from \(I_N\) in YM-R165 (1), including its reduction from arbitrary \(h\ge b(t)\) to \(b(t)\). Its positive-transfer and axis inequality gives
\[
       0\le K(h;n,t)\le(2n/b(t)-1)^3 K_{b(t)}(t).
\]
Divide by \((2n)^3\) and use (2). This gives (3) since \(b(t)^{-3}=O((\log t/t)^{3/4})\). Neither scale changes the bare parameter inside this comparison.

## Not done / not checked

GAP: the estimate compares logarithms only up to bounded errors on cold rectangles. The sharp constant and differentiated insertion of YM-R162 do not follow at the enlarged range. The physical density improvement does not bound the total trace defect there by a small absolute constant, and proves no continuum construction, uniqueness or mass gap.

## Resume here

Test the seam coverage, (9), (12) and the smaller injective region separately. Replacing the maximum plaquette hypothesis by a moment hypothesis could remove the logarithm in the width selection. At that point the \(W\log(2b)/t\) error would still have to be carried in any claim beyond a logarithmic upper bound.
