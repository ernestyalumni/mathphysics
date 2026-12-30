# YM-SEED71qvzxoq. Weighted level counts and the rank required by the Wilson cylinder tolerance

## Result

Take the ordinary gauge-projected Wilson transfer T on the spatial cube of side \(2m\), \(t=\beta\to\infty,\ \log m\asymp t,\ V=(2m)^3\). Normalize \(U=T/\|T\|\). List the positive eigenvalues \(u_i\) in decreasing order with multiplicities. Write \(z(h)=\log\operatorname{Tr}U^h\). Put
\[
 b=\lceil512t^{1/3}\rceil,\quad L=\log t,\quad
 c=\pi^2/15,\quad \mathcal S(x)=4(c/27)^{1/4}x^{3/4}\quad(x\ge0).
\]
For the tolerance of SEED71qvzl (7), the log of the minimum rank needed to approximate \(U^b\), **both** in operator norm and in trace norm, is
\[
 \boxed{\qquad
       (\mathcal S(200)+o(1))\,V(L/b)^{3/4}
       \qquad\text{at error } t^{-200V}.
 \qquad}                                                           \tag{1}
\]
A positive approximation by actual pinned length-b sections achieves the same leading log rank. The power \(m/b\) is applied to the generalized eigenvalues of \((G_2,G)\) on the positive space of the length-b Gram G. Sections 2 and 4 give the level counts in this matrix, its weighted tails, and the part of its physical count that remains unpaid. Bound (1) concerns approximating the short operator. The physical scalar threshold alone need not require this rank.

**Conjectured** conditional on **Source-claims** SEED71qvzxoo (OO) (2) and its paper dependencies. The local estimate (8) uses the transfer convention of SEED71qvzq §1 and the elementary harmonic bandwidth of R467. The matrix applications use SEED71qvzl §§2, 6 and SEED71qvzx (2). For the determinant selection see also the independent companion to qvzl at 298720c33 §3. We include the selection argument. No numerical contraction or sampling is used.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 07c6e8e1c "$N" | grep -E 'YM-SEED71(qvzl-|qvzq-|qvzx-|qvzxoo-)'
git show 298720c33:"$N/YM-SEED71qvzl-codex-powered-certificate.md" | grep -n determinant
~~~

## 1. The full count at a polynomial scale

Fix \(h\asymp t^\alpha L^\nu\) with \(\alpha>0,\ \nu\in\mathbb R\) fixed. Define
\[
 R=V/h^3,\quad x_i=-h\log u_i/R,\qquad d_x=\#\{i:x_i\le x\}.
\]
Thus \(R\to\infty\). For every fixed \(s>0\), OO (2) on this same spatial cube gives
\[
 R^{-1}\log\sum_i e^{-sR x_i}=z(sh)/R\longrightarrow c s^{-3}.        \tag{2}
\]
No differentiation of the error in OO is needed. Under weights proportional to the summands in (2), \(x_i\) concentrates about \(y=3c s^{-4}\). In fact the upper tail \(x_i\ge y+\epsilon\) has log probability divided by R bounded in the limit above by
\[
          c[(s-\delta)^{-3}-s^{-3}]-\delta(y+\epsilon)<0
\]
for all sufficiently small fixed \(\delta>0\). For the lower tail use \(s+\delta\) and \(+\delta(y-\epsilon)\). Hence for every \(x>0\),
\[
                      R^{-1}\log d_x\longrightarrow \mathcal S(x). \tag{3}
\]
For the upper bound minimize \(sx+c s^{-3}\) over s. For the lower bound take \(0<y<x\), set \(s=(3c/y)^{1/4}\) and use the window \(|x_i-y|<\epsilon<x-y\). Its log cardinality divided by R is at least \(c s^{-3}+s(y-\epsilon)+o(1)\). Let \(\epsilon\downarrow0\) and \(y\uparrow x\). The same proof gives (3) for counts on \((x_0,x]\) with \(0\le x_0<x\), and for thresholds tending to x by squeezing.

For the upper tail weighted at h the answer for \(x>3c\) is
\[
 R^{-1}\log\sum_{x_i>x} e^{-R x_i}
                     \longrightarrow \mathcal S(x)-x .             \tag{4}
\]
For the upper bound use \(s=(3c/x)^{1/4}<1\) and pay \(e^{-(1-s)Rx}\) against (2). For the lower bound use (3) on \((x,x+\epsilon]\). At \(0<x\le3c\) the limit is c by taking windows just above \(3c\) and the total trace upper bound. In particular the minimum rank giving a fixed fractional trace-norm error in \((0,1)\) for \(U^h\) has log rank \((4c+o(1))R\). Indeed all levels through \(3c-\epsilon\) have vanishing total fraction, and keeping all through \(3c+\epsilon\) suffices. Positive spectral truncation minimizes the trace-norm error by singular-value ordering.

## 2. Transfer to the short-cylinder matrices

Write \(\mathcal V\) for the columns of qvzl (6), \(G\) for their length-b Gram and \(G_2=\mathcal V^*\mathcal V\) for the length-\(2b\) matrix. In the pinned form take \(H=G^\dagger\), and more generally take the positive H used in qvzl whenever its (7) holds. Put
\[
 A=\mathcal V H\mathcal V^*,\quad
 \rho_i=\lambda_i(H^{1/2}G_2H^{1/2}),\quad
 a_i=\rho_i/\|T\|^b,\quad
 \widehat x_i=-\frac{h}{bR}\log(\rho_i/\rho_1).
\]
The \(\lambda_i\) are ordered eigenvalues. Pad the sequence with zeros of infinite energy. All claims involving these data assume the actual inequalities
\[
 0\preceq A\preceq T^b,\qquad
                 \operatorname{Tr}(T^b-A)\le\|T\|^b t^{-200V}.      \tag{5}
\]
Put \(\mathcal L=VL,\ D_b=bR/h\). By min–max and equality of nonzero Gram spectra,
\[
       0\le u_i^b-a_i,\qquad
       \sum_i(u_i^b-a_i)\le e^{-200\mathcal L},\qquad
       1-e^{-200\mathcal L}\le a_1\le1 .
\]
For any fixed \(x>0\) such that \(D_b x\le(200-\epsilon)\mathcal L\) eventually for some fixed \(\epsilon>0\), every \(x_i\le x\) has
\[
 |\widehat x_i-x_i|\le 4e^{-\epsilon\mathcal L}/D_b .
\]
For every i one has \(\widehat x_i\ge x_i-2e^{-200\mathcal L}/D_b\). Since \(D_b\to\infty\), squeezing transfers (3) to the matrix at these thresholds, including windows with upper edge x. For \(D_b=o(\mathcal L)\) this works at **every** fixed x. Then (2) and (4) hold with \(\widehat x_i\) as well. For (2) bound the sum above by the true sum times \(a_1^{-sh/b}\) and below by windows near \(3c/s^4\). For (4) use the matrix version of (2) and those counts. No eigenvectors or identification of individual states through degeneracies are needed.

## 3. Sharp rank at the qvzl tolerance

Choose
\[
            h=(b/L)^{1/4},\qquad R=V(L/b)^{3/4},\qquad D_b=\mathcal L .
\]
This is an allowed choice at \(\alpha=1/12,\ \nu=-1/4\). A rank below \(d_{200-\delta}\) for any fixed \(0<\delta<200\) cannot achieve operator error \(e^{-200\mathcal L}\), by testing a unit vector in the nullspace inside the indicated spectral span. For the upper bound choose \(d=d_{200+2/L}\). Since \(R=o(V)\),
\[
 \sum_{i>d}u_i^b\le e^{-(\mathcal L-R)(200+2/L)+z(h)}
                  \le e^{-200\mathcal L-2V+O(R)}.                  \tag{6}
\]
The spectral truncation therefore gives (1) by (3), taking \(\delta\downarrow0\). By §2 every (5) matrix already has the same log count as the full spectrum through each fixed \(0<x\le 200\). At equality squeeze the count between the lower bound at \(200-\delta\) and the true upper count at \(200+\delta\). Individual-level accuracy at equality is not implied.

For attainment by Wilson sections let \(M=U^b\) and \(k=2d\). Choose k slice configurations with joint density proportional to the determinant of the k by k matrix \(M(x_i,x_j)\) relative to product Haar. Multiplying M by a common positive number leaves this unchanged. Its normalization is \(k!e_k\), where \(e_k\) is the elementary symmetric polynomial of the eigenvalues \(u_i^b\). Indeed the squared feature volumes expand in squared minors, each with integral \(k!\) by orthonormality. One may first use finitely many eigenfunctions and then monotone convergence of the nonnegative sums. There are at least k positive eigenvalues for large t by (3) at a fixed larger threshold.

The integral of the residual diagonal equals the trace residual for orthogonal projection of the features. Appending a new feature multiplies the Gram determinant by its squared distance to the selected span. Thus the expectation of the normalized trace residual is
\[
                  (k+1)e_{k+1}/e_k
                  \le \frac{k+1}{k+1-d}\sum_{i>d}u_i^b .
\]
For the inequality, each set of \(k+1\) indices has at least \(k+1-d\) members beyond d. Remove each such member and enlarge the remaining sum to \(e_k\). Determinants vanishing on dependent inputs cause no contribution, including after appending a feature. This proves (5) outside probability at most \(e^{-V}\) by (6) and Markov, with \(\log k=(\mathcal S(200)+o(1))R\). The spectral definition of d and the determinant law here are for existence. This argument supplies no efficient means of drawing those pins.

There is a related deterministic **upper** at the same leading exponent. Under the separate finite algorithm of SEED71qvzx (2), take rational t, integer \(h'=\lfloor s h\rfloor\), \(s=(3c/200)^{1/4}\), and bit parameter \(v=\lceil(200\mathcal L+2V)/\log 2\rceil\). Rounding up by a further bounded number of bits is harmless. Its selected matrix side k satisfies
\[
 \log k\le z(h')+\frac{h'}{b-h'}\big(2z(h')+v\log2+O(\log m)\big)
                 +O(\log(\mathcal L+2))
            \le [cs^{-3}+200s+o(1)] R .
\]
Here \(h/b=R/\mathcal L\) and \(z(h')=O(R)\). One can use any computable integer approximation with \(h'/h\to s,\ v\log2/\mathcal L\to200\) and \(v\log 2\ge 200\mathcal L+2V\). The coefficient is \(\mathcal S(200)\). The \(bm^2\) spatial sweep times the logarithm of the bit scale is \(o(R)\) on these returns. Thus the log work beyond polynomial input factors is \(O(R)\), with no sharp constant claimed for work. In fact the selected kernel also attains (1). To see this, restore the common factor removed in qvzx §2, and write \(\widetilde T\) for the polynomial transfer. By (4)–(6) there,
\[
  \|T-\widetilde T\|\le \rho\|T\|,\qquad
  \rho\le 2^{-v}/(128m),\qquad
  \lambda_i(\widetilde T)\le \lambda_i(T).
\]
The first inequality uses absolute values in the pointwise comparison. Telescope the b factors, using the trace norm on the longer adjacent power of length at least \(j=\lfloor(b-1)/2\rfloor\). Thus
\[
 \|T^b-\widetilde T^b\|_1/\|T\|^b
       \le b\rho e^{z(j)}=o(e^{-200\mathcal L})
\]
since \(z(j)=o(V)\) by OO. The finite polynomial space embeds isometrically on the grid as in qvzx §2. Lift the grid approximation of qvzx (7) back by this isometry and multiply by \(\operatorname{Tr}\widetilde T^b\). Its residual from \(\widetilde T^b\) divided by \(\|T\|^b\) costs at most \(\tau/\sigma\le 2^{-v}/(64p)\) in trace norm with \(p=m/b\) and the stopping parameters of qvzx §3. This proves the operator approximation with the desired trace accuracy. The order in (5) against the **true** transfer need not hold. Nevertheless the ordered eigenvalue comparison in §2 holds, since the lifted approximation is dominated by \(\widetilde T^b\) and the latter has ordered eigenvalues bounded by those of \(T^b\). The summed eigenvalue error is at most the trace-norm error. All matrix count conclusions below therefore also apply to this deterministic construction with its restored scale.

## 4. What remains at the physical time

For (5) take physical matrix energies
\[
 e_i=(m/b)\log(\rho_1/\rho_i),\qquad e_1=0,
 \qquad S_*=\sum_{i\ge2}e^{-e_i}.
\]
Write \(E_i=-m\log u_i\) for exact energies. For every fixed \(a>0\) put \(Y=V/t^a\). Then the physical tails satisfy
\[
 \boxed{\qquad
 \frac{1}{Y}\log\sum_{e_i>Y}e^{-e_i}\longrightarrow-1,\qquad
 \log\big(1+\#\{i\ge2:e_i\le Y\}\big)=o(Y).
 \qquad}                                                           \tag{7}
\]
Both statements hold also for the \(E_i\). Indeed choose \(h=t^p\) with \(p>\max(a/3,1/12)\). At \(s=1\) in (2) the log partition is \(O(V/h^3)=o(Y)\), also for the matrix by §2. The contribution from \(e_i>Y\) is at most \(\exp[-(1-h/m)Y+o(Y)]\). The same comparison bounds the count through Y by \(\exp[(h/m)Y+o(Y)]\). In fact, for each fixed \(J>0\) one can take \(3p>a+J\), making both the log count and the upper error in the log tail about \(-Y\) at most \(o(Y/t^J)\). This refinement uses a fixed polynomial width for each J.

To prove the lower bound in (7), we need a state just above Y. The convergence at polynomial times alone does not ensure this. We use the following Wilson estimate.

### A bound on gaps between consecutive logarithmic levels

Let \(t\ge1\). On the site-invariant sector of the ordinary transfer, with side at least six, write \(w_i=-\log u_i\). Uniformly in the volume and i,
\[
             0\le w_{i+1}-w_i\le C+8\log(1+t+w_i).                 \tag{8}
\]
The proof uses only a local electric calculation. Use raw probability Haar at every link. Write \(T=M D M\) on this sector, with M the product of spatial half weights and D the product of the single-link convolutions with kernel \(d_t(x,y)=\exp[t(x\cdot y-1)]\). The site average drops on invariant inputs since D and M commute with site rotations. Relative kernel estimates below are tested on invariant inputs, whose absolute values remain invariant. All electric eigenvalues are positive, M is invertible at each finite box and the invariant space is infinite dimensional by powers of one plaquette. Thus all ordered \(u_i\) used in (8) exist and tend to zero.

Let f denote multiplication by the real quaternion component of one elementary spatial plaquette. It preserves this invariant sector and has norm one. Use integer \(n\ge C_0(t+1)\) with a sufficiently large absolute \(C_0\). We first claim the form bound
\[
                   fUf\preceq C (1+n/t)^4 U+e^{-n} I .              \tag{9}
\]
Use the harmonic degree on each \(S^3\), equal to twice the spin. On degree k the electric eigenvalue is \(2e^{-t} I_{k+1}(t)/t\). This follows by integrating
\(\sin((k+1)\theta)/\sin\theta\) against
\((2/\pi)e^{t(\cos\theta-1)}\sin^2\theta\,d\theta\)
and dividing by \(k+1\), using the Bessel recurrence. The neighboring ratios, in either direction for degrees through \(n+1\), are at most \(C(1+n/t)\). Indeed \(0<I_{\ell+1}/I_\ell\le1\) by the positive integral for \(t^{-\ell}I_\ell\) with weight \(e^{tx}(1-x^2)^{\ell-1/2}\) on \([-1,1]\), taking its log derivative. The backward ratio is \(2\ell/t+I_{\ell+1}/I_\ell\).

For the four plaquette links in D replace each kernel by
\[
        e^{-2t}\sum_{j=0}^{n}\frac{[t(1+x\cdot y)]^j}{j!}.
\]
Every term is positive semidefinite by tensor powers, so the result \(D_n\) satisfies \(0\preceq D_n\preceq D\). Its range on each of these links has degree at most n, with all other links unrestricted. Also
\[
      0\le D(x,y)-D_n(x,y)\le e^{-n} D(x,y)
\]
pointwise. Indeed the relative tail for an exponential with argument \(0\le z\le 6t\) is a Poisson upper tail bounded by \(\exp(-2n+(e^2-1)6t)\), and a sum over four links fits by the choice of \(C_0\).

Multiplication by f shifts the four degrees by one up or down and leaves all others fixed, by the harmonic decomposition of a linear coordinate times a homogeneous harmonic. This is the bandwidth used in R467. For each of at most sixteen shift patterns the blocks have separately orthogonal inputs and outputs, and each block is contractive. On output degrees at most n on the four links the product of electric eigenvalue ratios is bounded by \(C(1+n/t)^4\). Cauchy over patterns therefore gives
\[
       \langle f\psi,D_n f\psi\rangle
           \le C(1+n/t)^4\langle\psi,D\psi\rangle .
\]
Put \(\psi=M\varphi\). The omitted part is bounded by \(e^{-n}\langle|\varphi|,T|\varphi|\rangle\) on invariant \(\varphi\), since M is positive. Commuting f through M and dividing by the true norm gives (9).

Choose \(n=\lceil C_0(1+t+w_i)\rceil\) and let P project onto the first i eigenvectors, resolving ties arbitrarily. Let \(P_n\) project onto degree at most n in one fixed link of f. We have
\[
              \|(I-P_n)U\|\le e^{-n},\qquad
              \|(I-P_n)P\|\le e^{-n+w_i}.
\]
Indeed the output link x is in four spatial half plaquettes and one electric link. Their product is \(e^{-3t+t l\cdot x}\) for \(|l|\le3\). Expand \(e^{-6t}\exp[t(3+l\cdot x)]\) to degree n. The same relative bound on the positive kernel controls the operator error using absolute values. Orthogonal projection does at least as well in norm, and the inverse of U on P costs \(e^{w_i}\).

For any real a, a unit vector \(\psi\) in P satisfies
\[
                            \|(f-a)\psi\|\ge c_0 n^{-2}.             \tag{10}
\]
To see this for the band restriction \(p=P_n\psi\), freeze every other link and rotate the selected one so \(f=\cos\theta\). Its unit quaternion is \((\cos\theta,\sin\theta\,\omega)\) in these coordinates. For each \(\omega\in S^2\), \(\sin\theta\,p(\cos\theta,\sin\theta\,\omega)\) is a trigonometric polynomial of degree at most \(n+1\). Its squared sup is at most \(C n\) times its squared circular norm by Cauchy. The interval where \(|\cos\theta-a|\le\delta\) in \([0,\pi]\) has length at most \(C\sqrt\delta\). Integrate in \(\omega\), using the change \(\omega\mapsto-\omega\) on the reflected semicircle and the Haar weight proportional to \(\sin^2\theta\). The squared mass of p in this interval is at most \(Cn\sqrt\delta\|p\|^2\) after all links are integrated. Take \(\delta=c' n^{-2}\) with small \(c'\). The bound on \(\|\psi-p\|\) leaves at least half the mass of \(\psi\) outside the interval, proving (10).

Take a normalized eigenvector of the finite compression \(P f P\) on P and its eigenvalue a. By (10), \(\|(I-P)fP\|\ge c_0 n^{-2}\). This equals \(\|P f(I-P)\|\). Using \(U\succeq u_i P\) and (9) on the complement gives
\[
          c_0^2 n^{-4}u_i
                   \le C(1+n/t)^4 u_{i+1}+e^{-n}.
\]
Increase \(C_0\) if needed to absorb the exponential term. This proves (8). The local calculation uses the full invariant sector and does not impose a half-translation projection.

### Completing the weighted bound

Use (8) at the last state with \(E_i\le Y+1\). The next energy is at most
\[
             Y+1+m[C+8\log(1+t+(Y+1)/m)]=Y+o(Y).
\]
Here \(m\log m=o(Y)\). This supplies the lower bound in (7) for the true tail. Also \(bE_{i+1}/m=o(VL)\), so by (5) the corresponding ordered matrix energy differs by at most \(O((m/b)e^{-199VL})=o(1)\). The buffer of one ensures inclusion in its strict upper tail. This proves (7).

For example let \(n_*(v)=\#\{i\ge2:e_i\le v\}\). The remaining **absolute** estimate needed for one sufficient physical test is
\[
 \limsup_{t\to\infty}
 \left[e^{-Y}n_*(Y)+\int_0^Y e^{-v}n_*(v)\,dv\right]\le .030 .     \tag{11}
\]
Indeed the left expression before the limsup is exactly the retained excited mass. Equation (7) discards the rest with exponentially small absolute cost. Using qvzl (13),
\[
 K_m=2\log(1+S_*)-\log(1+\sum_{i\ge2} e^{-2e_i})+o(1)
                        \le2 S_*+o(1).
\]
Hence (11) gives \(\limsup K_m\le .060<.061\). This requires the actual count through Y with its multiplicities. The log estimate \(o(Y)\) for \(n_*(Y)+1\) allows an order-one extra state at fixed energy and does not imply (11).

## 5. How many levels lie just above the cut

There is a uniform version of the spacing argument. With \(w\ge0,\ H_0=1+w,\ t\ge1\), set \(r(w)=\#\{i:w_i\le w\}\). Then for absolute positive constants
\[
 \boxed{\quad
 r(w+D_w)-r(w)\ge c_* H_0^{-4} r(w),\qquad
 D_w=C+4\log H_0+4\log(1+H_0/t).
 \quad}                                                            \tag{12}
\]
Thus the width on this **one-step** scale stays bounded for bounded w even as t increases. We give the proof separately since it adds a complex rotation and a different multiplier to the elementary proof in §4.

On one selected link let \(A_\tau\) average the substitution \(x\mapsto(\cosh\tau+\mathrm i n\sinh\tau)x\) over unit imaginary quaternion axes n, using the complex scalar \(\mathrm i\). In the complexified defining representation this factor has determinant one with eigenvalues \(e^{\pm\tau}\). The substitution averaged over axes on a degree-l spherical harmonic acts by
\[
 a_l=\frac{1}{l+1}\sum_{j=0}^l e^{(l-2j)\tau}\ \ge\ \tfrac14 e^{l\tau/2}.
\]
Indeed the harmonics are matrix coefficients of the lth symmetric power, and conjugation averaging gives the normalized trace. For the analytic kernel identities here one can first take polynomials and then take Taylor limits uniformly on the compact complex orbit. In particular the Fourier projections of the transformed kernels have these multipliers. We use no bounded extension of \(A_\tau\) on arbitrary square-integrable functions.

For the electric product D and the full transfer on invariant inputs, the absolute transformed kernels are bounded respectively by
\[
       e^{t(\cosh\tau-1)}D(x,y),\qquad
       e^{3t(\cosh\tau-1)}(MDM)(x,y).
\]
Indeed the real part of the continued linear exponent on this link changes by at most those exponent costs. In the second expression use the same five incidences as in §4. These bounds hold before any site averaging. In the first expression \(A_\tau D\) is positive semidefinite by the positive multipliers.

Take
\[
  \tau=\min(1,\sqrt{H_0/t}),\qquad k=\lfloor1/\tau\rfloor,\qquad
  N=\lceil C_1 H_0/\tau\rceil
\]
for a sufficiently large fixed \(C_1\). For the spectral projection P through w and any unit \(\psi\) therein, the norm of its degree \(\ge N\) tail on one link is at most
\[
             4e^{w-N\tau/2+3t(\cosh\tau-1)} .
\]
This follows by writing \(\psi=U b_0\), \(\|b_0\|\le e^w\), and applying the multiplier and the kernel bound. For the electric D the part with any one of the four selected labels at least N is bounded in positive order by the **sum** of four transformed kernels \(A_\tau D\), each multiplied by \(4e^{-N\tau/2}\). This follows on the product harmonic blocks and uses no absolute truncation of their kernels.

Use \(f_k=\cos(k\arccos f)\). Its norm is at most one. It moves each of the four labels by at most k. Group each of those labels in consecutive blocks of k. Each four-block tuple meets at most \(3^4\) input tuples and conversely. Other labels stay fixed. On output labels below N the ratio of the largest output electric eigenvalue to the smallest input eigenvalue on any neighboring pair is bounded by
\[
                   C_{C_1}(1+H_0/t)^4 .
\]
For \(H_0\le t\), use \(I_\ell/I_{\ell+1}\le1+2(\ell+1)/t\) and \(I_{\ell+1}/I_\ell\le1\) from §4 to bound this by \(\exp[C k(N+2k+1)/t]\), since the distance between any two labels on neighboring blocks is at most \(2k\) in each coordinate. The exponent is bounded in terms of \(C_1\). For \(H_0>t\), \(k=1\) and use the four one-step ratios directly. Cauchy over neighboring blocks and the positive high-label comparison give
\[
 f_k U f_k\preceq C_{C_1}(1+H_0/t)^4 U+
                       16e^{-N\tau/2+t(\cosh\tau-1)} I.             \tag{13}
\]
The magnetic multipliers commute with \(f_k\), and the additive term uses the pointwise bound against absolute values.

For \(\psi\) as above truncate one link below N and call the result p. In the coordinates of (10),
\[
        \sin^2\theta\int_{S^2}|p(\cos\theta,\sin\theta\,\omega)|^2\,d\omega
\]
is a nonnegative even trigonometric polynomial of degree at most \(2N+2\). Under \(\theta\mapsto k\theta\bmod 2\pi\) on the full circle, only frequencies divisible by k survive. Each coefficient has modulus at most the zeroth coefficient. The pushed density is thus bounded by \(C(1+N/k)\) times its mean. The same near-level argument as (10) gives, for every real a,
\[
            \|(f_k-a)\psi\|^2\ge c(1+N/k)^{-4}
                              \ge c' C_1^{-4} H_0^{-4}.
\]
Here the removed norm can be taken below \(1/10\) since \(t(\cosh\tau-1)\le H_0\). The full-circle calculation computes the same masses as the principal semicircle because the tested function of \(\cos(k\theta)\) is even.

Take an orthonormal eigenbasis of \(P f_k P\) on P. Summing the squared leakage over all these vectors gives
\[
               \|(I-P) f_k P\|_{\rm HS}^2
                     \ge c' C_1^{-4} H_0^{-4} r(w).
\]
Let Q project onto levels above \(w+D_w\). Testing (13) on Q gives
\[
 \|Q f_kP\|^2=\|P f_kQ\|^2\le e^w\|Q f_k U f_k Q\|
       \le C_{C_1}(1+H_0/t)^4 e^{-D_w}
                 +16e^{w-N\tau/2+t(\cosh\tau-1)} .
\]
First fix \(C_1\) large enough and then C in \(D_w\) large enough that the right side is at most \(c'C_1^{-4}H_0^{-4}/2\). Its contribution to the squared Hilbert–Schmidt norm is at most this quantity times \(r(w)\). The remaining projection \(I-P-Q\) must have rank at least the remaining squared Hilbert–Schmidt norm, since the operator norm of the multiplication is at most one. This proves (12).

### Consequence for the first discarded energies

There is a strict enhancement over the single-state lower bound in §4 if one also uses **Source-claim** SEED71qvzq (1). With the same Y, for some \(c_a>0\) and all sufficiently large t,
\[
 \log\sum_{e_i>Y}e^{-e_i}
       \ \ge\ -Y+c_a\,\frac{Y}{m}\sqrt t\,\log m .                  \tag{14}
\]
The same bound holds for the exact energies. To check this take \(w=(Y+1)/m\). In qvzq choose an integer length \(r_0'\asymp\sqrt t\) within its range, a bank of \(M_0\asymp V/t^{3/2}\) tests and an integer \(d_0\asymp w\sqrt t\) small enough that the energy ceiling \(C d_0/r_0'\le w\). This is admissible since \(d_0/M_0=O(t^{2-a}/m)\). That estimate gives
\[
        \log r(w)\ge\log {M_0\choose d_0}
                       \ge d_0\log(M_0/d_0)\ge c' w\sqrt t\log m.
\]
The window in (12) loses only \(O(\log m)\) in this log count. Its energies are at most \(Y+1+O(m\log m)\). The unit buffer and the \(O(m\log m)\) loss are \(o(w\sqrt t\log m)\). All corresponding matrix energies have error \(o(1)\) uniformly by (5) and \(b(w+D_w)=o(VL)\). This proves (14), consistent with (7) since \(\sqrt t\log m=o(m)\). Even the retained log count through Y has the same lower order bound by using \(w=Y/(2m)\). Thus this physical cutoff still leaves a very large number of states.

**GAP.** The physical weight in (11), the matching to the issued regulators and the continuum attachment are separate from the polynomial-time hypothesis. The operator rank in (1) can be prohibitively large. There is no physical passing value or continuum mass gap proved here.
