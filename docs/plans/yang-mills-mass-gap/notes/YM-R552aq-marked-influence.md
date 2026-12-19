# YM-R552aq. Mean collar errors from two marked output bonds

## Result

For the native coarse mixing route, a mean conditional error at
one physical collar width can replace uniform influence bounds.
Two stopped Hellinger estimates bound it by a sum of marked
two-bond tests under partially observed histories. There is no
minimum density factor for an entire collar or torus. Errors
smaller than every power of the opening mesh suffice, including
a weak variance defect of that size. Only one long returned
delay per opening is needed for this conclusion.

## Labels

**Conjectured** for these paper implications under R552aj–am.
**Source-claims** for the issued family and its OS reconstruction.
The smallness of the marked tests and the weak variance estimate
are open physical inputs. No unconditional spectral claim.

## Evidence

### 1. Actual local update and its defect

Work on the R552al ordinary unselected tori, opening \(k<N\)
and law \(\nu\) of \(Y_k\), the actual output. Use R552an
Sections 1–3 for comparison and CM1 Sections 1–4 for the
distinction between the actual posterior and absolute activity
budgets. Here the comparison is in the mean under \(\nu\).
Use one cell per site with its four positive bonds. A cube \(V_x\)
of side \(n=n(k)\) has physical side
\(\ell_-\le n a_k\le\ell_+\) with fixed positive bounds.
Let \(C_x\) consist of all other cells within max-distance
\(Hn\) of the cube, for a fixed positive integer \(H\).
Let \(D_x\) be the rest. All distances on the lattice are
periodic. Use the full exterior projection \(P_x\) and define
\(K_x\) by replacing only \(V_x\) with a draw given \(C_x\),
leaving both \(C_x,D_x\) as they were. Set
\[
 \delta=\max_x\mathbb E_\nu
   {\rm TV}(\nu(V_x\mid C_x,D_x),\nu(V_x\mid C_x)),                \tag{1}
\]
with TV half the integral of the absolute density difference.
Equivalently average the TV between the joint law of \(V_x,D_x\)
given the collar and the product of those two marginals. For
every bounded real \(u\) with cube oscillation \(o_x(u)\),
\[
              \nu|(K_x-P_x)u|\le\delta\,o_x(u).                  \tag{2}
\]
One can use any trial replacement kernel depending only on
the collar by charging its own mean TV in (1). The true collar
law costs at most twice that much by convexity and conditioning.

The last-step positive product noise gives continuous strictly
positive output densities on each finite torus by integration.
Taking marginals and ratios gives continuous conditional
kernels. Gauge changes act separately on the bonds by
Haar-preserving maps, so invariance gives equivariance also for
the collar kernels. Thus updates preserve continuity and gauge
invariance of tests. In general \(K_x\) does **not** preserve
\(\nu\). No approximate dynamics will be treated as stationary.

### 2. Bound (1) by actual partially observed marks

Use squared Hellinger distance
\(h^2(P,Q)=1-\int\sqrt{dP\,dQ}\).
For two positive sequential laws with finitely many coordinates,
write \(P_i,Q_i\) for their kernels given the same prefix. Then
\[
 h^2(P,Q)\le 10\sum_i\mathbb E_P h^2(P_i,Q_i).                    \tag{3}
\]
To see this, write \(L_i=dQ_{\le i}/dP_{\le i}\), \(L_0=1\).
Stop just after the first \(L_i>4\), or at the end, and call
the time \(\tau\). The stopped likelihood is \(L_\tau\).
Telescoping the square root gives
\[
 h^2_{\rm stop}=1-\mathbb E_P\sqrt{L_\tau}
  =\sum_i\mathbb E_P[{\bf1}_{\tau\ge i}\sqrt{L_{i-1}}\,
                                    h^2(P_i,Q_i)]
  \le 2\sum_i\mathbb E_P h^2(P_i,Q_i).
\]
The further loss of affinity is at most
\(\mathbb E_P[{\bf1}_{L_\tau>4}\sqrt{L_\tau}]\).
For \(u>2\), \(u\le 2(u-1)^2\), so this is at most
\(4h^2_{\rm stop}\), since \(\mathbb E_P L_\tau=1\).
This proves (3) even when an exceptional likelihood jump is
very large. No probability bound under an independently
resampled global exterior is required.

Suppress \(x\). Choose fixed orders of the individual bonds
in \(V,D\). For \(e\in V,f\in D\), condition on
\(Z=(C,V_{<e},D_{<f})\). Put
\[
 \begin{split}
 r(u,v)&=\mathbb E[p_e(u)p_f(v)\mid Z],\\
 t(u,v)&=\mathbb E[p_e(u)\mid Z]\mathbb E[p_f(v)\mid Z],\\
 J_{ef}(Z)&=\tfrac12\int
       \frac{|\operatorname{Cov}(p_e(u),p_f(v)\mid Z)|^2}
       {(\sqrt{r(u,v)}+\sqrt{t(u,v)})^2}\,du\,dv .                \tag{4}
 \end{split}
\]
Here the hidden data are the actual \(Y_{k+1}\) and last
site and bond tags, with their own joint law. Given those data
the observed bonds have independent Haar densities
\[
 p_e(u)=\exp[\rho\,{\rm ReTr}(uP_e^{-1})/2]/Z_\rho,\quad
 \rho=\beta(N,p,k+1)\,{\rm kernel.penalty},
\]
where \(P_e\) here denotes the selected SU(2) prediction, and
\(Z_\rho\) normalizes one bond. This follows by conditioning
in `RG/Block`, integrating unobserved noises to one. Neither
marked bond has been observed in \(Z\). In particular \(r\)
is the joint density given \(Z\), \(t\) the product density,
and \(J_{ef}=h^2(r,t)\in[0,1]\). One may upper bound it by
half the integrated absolute covariance since
\((\sqrt r+\sqrt t)^2\ge|r-t|\).

Define \(\mathcal J=\max_x\sum_{e\in V_x,f\in D_x}
\mathbb E_\nu J_{ef}(Z)\). Then
\[
                         \delta^2\le200\mathcal J.               \tag{5}
\]
Indeed given \(C\), compare the joint and product laws, revealing
all of \(D\) first, then \(V\). The first marginal agrees. Apply
(3) to the remaining coordinates. At \(e\) the two kernels
are its laws given \(C,V_{<e},D\) and \(C,V_{<e}\).
Averaging their squared Hellinger distance over \(D\) given
\(C,V_{<e}\) gives exactly the joint-versus-product squared
Hellinger distance of \((e,D)\) given \(C,V_{<e}\), by
factorizing their common \(D\) marginal. Now reveal \(e\)
first, then \(D\), in this comparison. Apply (3) again.
Averaging at each \(f\) over \(e\) given \(Z\) gives exactly
(4) by the same identity. Both expectations use the actual
prefix distribution. Finally TV is at most \(\sqrt{2h^2}\)
by Cauchy–Schwarz on the sum and difference of the square
roots. Jensen and the two factors ten give (5).

For example, if the unconditional \(\mathbb E J_{ef}\)
is bounded by \(A_k e^{-\alpha_k d(e,f)}\) uniformly for
these specified reveal orders, then
\[
 \mathcal J\le C_H n^8 A_k e^{-\alpha_k Hn}
                           \quad(\alpha_k n\ge1).                \tag{6}
\]
Here \(d\) is base-cell max-distance. For each of the \(4n^4\)
inside bonds, count outside bonds in shells
\([jn,(j+1)n)\), \(j\ge H\), by \(4(2(j+1)n+1)^4\)
and sum geometrically with the polynomial factor.
The premise in (6) is on a different conditioning set from
the fully observed mixed log derivative in CM1. The marks
are gauge compatible after integrating over \(u,v\).
In particular (5) asks for no bound at every pinned field.

### 3. Propagation without stationarity of the trial updates

Assume for real continuous invariant \(u\) at each regulator
\[
 \omega\,{\rm Var}_\nu(u)\le\langle u,A u\rangle_\nu+
             \epsilon n^{-4}\sum_x o_x(u)^2,\quad
 A=n^{-4}\sum_x(I-P_x),\qquad \omega>0,\quad\epsilon\ge0.         \tag{7}
\]
Take \(\omega\) common. Run \(u_v=\exp(-v B)f\) with
\(B=n^{-4}\sum_y(I-K_y)\). Write \(O_f\) for the global
oscillation, \(Z_f\) for bases of cubes meeting the support,
\(s_f=|Z_f|/n^4\), and \(d_*(x,y)\) for max-distance of bases
divided by \(n\). Use minimum distances for sets. Constant
observables can be omitted. If configurations differ only
inside \(V_x\), the \(K_y\) draws can be identical whenever
\(V_x\) misses \(C_y\). Otherwise pay one additional \(o_y\)
by first changing the exterior, then the inside. Thus
\[
 o_x(K_y u)\le o_x(u)+{\bf1}_{d_*(x,y)\le H+2}\,o_y(u).
\]
The indicator also covers overlaps. With
\(Q=(2H+5)^4 e^{H+2}\) this gives
\[
 n^{-4}\sum_x e^{d_*(x,Z_f)}o_x(u_v)
          \le s_f O_f e^{Qv},\qquad O_{u_v}\le O_f .             \tag{8}
\]
Indeed each weighted indicator column sums to at most \(n^4Q\)
times its input weight. For \(M\) cube bases the average update
therefore costs at most \(1+n^4 Q/M\). Sum its Poisson powers
at rate \(M/n^4\). This proves (8) on the finite torus.

Let \(W(v)={\rm Var}_\nu(u_v)\). Differentiating with respect to
the trial evolution, always using the original law, gives
\[
 \begin{split}
 W'(v)/2
 &=-\langle u_v-\nu u_v,Bu_v\rangle_\nu\\
 &\le-\omega W(v)+(\epsilon+\delta)s_f O_f^2 e^{Qv},\\
 W(v)&\le e^{-2\omega v}{\rm Var}_\nu(f)
  +\frac{2(\epsilon+\delta)s_f O_f^2}{Q+2\omega}
                            (e^{Qv}-e^{-2\omega v}).              \tag{9}
 \end{split}
\]
Indeed \(A\) annihilates constants and is self-adjoint.
Apply (7) and bound the replacement of \(A\) by \(B\) using
(2), \(|u_v-\nu u_v|\le O_f\) and (8).

For a second real function \(g\), \(d=d_*(Z_f,Z_g)\),
\[
 |\operatorname{Cov}_\nu(f,g)|\le \sqrt{W(v){\rm Var}_\nu(g)}
       + v s_f O_f O_g e^{Qv}(e^{-d}+\delta).                    \tag{10}
\]
Integrate the derivative of \(\langle u_v,g-\nu g\rangle_\nu\).
For \(A\), only \(y\in Z_g\) contribute by the full orthogonal
projection identity and each summand before \(n^{-4}\) costs at
most \(o_y(u_v)o_y(g)\). For \(B-A\) use (2) over all bases.
This also explains why replacing the generator **inside**
a stationarity identity without that last charge would fail.

These bounds apply to the required bounded measurable local
invariant \(f,g\) by first approximating on the same supports
at each finite regulator. Approximate in marginal \(L^2\)
by continuous functions, clip to the original real range,
and average over site gauges. This preserves the support and
range, and is a contraction toward the invariant target.
Use the right side of (9) in (10) before passing to the limit.
Complex pairings cost at most the sum for four real pairs.

### 4. One long reading for each opening

Write \(\mathcal L=\limsup_h\limsup_N\) in the order of
R552al at fixed \(k\), using the same issued refinement.
Suppose along some \(k\to\infty\)
\[
 \eta_k=\mathcal L(\epsilon+\delta),\qquad
           \eta_k=o(a_k^b)\quad\text{for every fixed }b>0.       \tag{11}
\]
Using \(\mathcal L(\epsilon+\sqrt{200\mathcal J})\) instead
suffices by (5). For instance (6) would pay the marked cost
if \((\alpha_k Hn-\log^+ A_k)/\log(1/a_k)\to\infty\).
The weak variance input is separate.

Take a fixed native future grid word and its matched output
product \(h_k\). R552am (3) bounds its modulus by \(B_f(k)\)
with \(\log^+B_f(k)=O_f(s_k)\), \(s_k=\log(1/a_k)\), by
R552ak Section 6 and R552ap Section 4. Here the subscript on
big O indicates word dependence. Its supports have bounded
physical extent and bounded \(s_{h_k}\). Use the reflected
partner and forward delay \(2j\) in schedule units. For each
fixed \(k,j\) the fitting condition gives
\(d\ge 2j/\ell_+-c_f\) with a fixed margin, since one loses
at most two cube widths and the support offsets. Let
\(Q_*=\max(1,Q,\omega)\) and \(v=j/(Q_*\ell_+)\).
Equations (9)–(10) with \(\sqrt{a+b}\le\sqrt a+\sqrt b\)
give for the centered output pairing
\[
 \mathcal L|C_k(j)|\le C_f (1+B_f(k))^2(1+j)
 \left[e^{-m j}+(\sqrt{\eta_k}+\eta_k)e^{j/\ell_+}\right],
 \qquad m=\frac{\omega}{Q_*\ell_+}>0.                            \tag{12}
\]
Indeed the full projection term pays \(e^{Qv-d}\),
the variance term \(e^{-\omega v}\), and all defects are
bounded at the stated growing exponential. Center each side
using the actual mean. By disjoint seed cones and alignment
this same pairing is the fine reflected one for the pullback,
including the mean correction, as in R552an (1).

Choose integers \(j_k\) with \(s_k=o(j_k)\) and
\(j_k=o(\log(1/\eta_k))\) on positive errors. For example
round up \(\sqrt{s_k\min(s_k^3,\log(1/\eta_k))}\), with
infinite logarithm at zero. For each \(k\) these delays are
fixed **before** the cutoff and period returns. Equation (12)
implies
\[
           \limsup_k(\mathcal L |C_k(j_k)|)^{1/j_k}
                                 \le e^{-m}.                     \tag{13}
\]
Taking a word-dependent large constant times \(s_k\) could also
absorb a fixed cost for a less ambitious rate. The stated choice
pays every fixed degree with one common rate.

Use the joint Gram construction in R552am Sections 3–4. In it
\(X=T^2\) is a positive contraction extending \(e^{-2H_{\rm OS}}\).
Write \(v_f\) for the centered native vector and \(u_k\) for
the combination with the subsequential matched coefficients.
Then \(\|u_k-v_f\|\to0\). For each fixed \(k\), the Gram contains
the translate by \(2j_k\), and
\(\langle u_k,X^{j_k}u_k\rangle\le\mathcal L|C_k(j_k)|\).
For \(e^{-m}<z<1\),
\[
 \|{\bf1}_{[z,1]}(X)v_f\|\le \|v_f-u_k\|+
              \left[z^{-j_k}\mathcal L|C_k(j_k)|\right]^{1/2}
                 \longrightarrow0.                             \tag{14}
\]
Only the moment of the approximant is divided by \(z^{j_k}\).
Doing this to the replacement error would lose the result.
There is no finite-period spectral support assumption. By the
determining family and native reduction, the centered spectrum
has no energies below \(m/2\), including zero, subject to all
the stated hypotheses. This is in schedule units. No statement
of existence or identification for a different returned law
is included.

### 5. Source checks

The `F` variables are repository-relative paths to the
corresponding R552 notes. The other working notes R552an and
CM1 were read for comparison with their pins on the local
tracker. The proof above derives the modified evolution directly.
`S` is the local November source and `V` its pin
`c1bb5a5566b2bad9d593980d470439f815895317`. These commands
displayed the inputs in the session.

```sh
git show 2f297663d:$FAJ |sed -n '148,165p'
git show 2f297663d:$FAK |sed -n '346,359p'
git show 2f297663d:$FAL |sed -n '99,119p'
git show 2f297663d:$FAM |sed -n '141,161p'
git show 2f297663d:$FAM |sed -n '161,225p'
git show 2f297663d:$FAP |sed -n '184,194p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/RG/History '92,123p'
so YM/RG/History '203,218p'
so YM/RG/Block '39,67p;118,131p;141,150p'
```

## Not done / not checked

**GAP:** No bound of size (11) has been shown for the physical
collar error or weak variance defect. The two-bond bound is
sufficient, with no converse asserted. A small result for one
pair does not control the sum. The constants do not justify
any one finite-torus inference. No measurements.

## Resume here

Audit the two reveal orders in (5), the charge for failure of
stationarity in (9)–(10) and the moving delay in (14).
Seek a direct estimate of (1) or (4) on the native law, keeping
posterior weights and any exceptionally bad collars.
