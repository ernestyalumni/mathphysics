# YM-SEED71qvzxps. A relative coupling response for the normalized odd state

## Result

Use the isotropic SU(2) transfer T of PQ on the spatial cube of side \(2m\), with even \(m\ge6\), spatial volume \(V=(2m)^3\) and Wilson price \(1-\operatorname{Re}U_f\) in unit quaternions. Differentiate the common coupling t at **fixed** m. Set
\[
 \begin{gathered}
 W=mV,\quad g=\log Z_m,\quad Z_j=\operatorname{Tr}T^j,\quad
 H=Z_{2m}/Z_m^2,\quad \zeta=1-H,\quad a=\log(2/\zeta),\\
 A=\bigwedge\nolimits^2 T,\quad G=\log\operatorname{Tr}A^m=2g-a,
 \qquad \Psi=A^{m/2}/\sqrt{\operatorname{Tr}A^m}.
 \end{gathered}
\]
Embed the exterior square in two copies with the orthogonal antisymmetric projection. The squared real kernel of \(\Psi\) is precisely the probability density of OW and PR §5. Write \(\|\cdot\|_2\) for Hilbert–Schmidt norm. For \(t\ge1\) the estimates are
\[
 \boxed{\begin{aligned}
   |G'|+|a'|&\le C W/t,\\
   4\|\Psi'\|_2^2&\le G''+C W/t^2,\\
   a''+4\|\Psi'\|_2^2
      &\le 2\operatorname{Var}_{m,t}(\mathcal S)+C W/t^2 ,
 \end{aligned}}                                                      \tag{1}
\]
where \(\mathcal S\) is the **total** ordinary unscaled action on one m-ring. The constants do not deteriorate as \(\zeta\) decreases. In particular for \(T_0\ge1\) and **every** finite interval I in the variable a,
\[
 \boxed{\quad
  \int_{T_0}^{2T_0}\|\Psi'\|_2^2\,dt\le C W/T_0,\qquad
  \int_{\{T_0<t<2T_0:\,a(t)\in I\}} |(\log\zeta)'|^2\,dt
                       \le C |I|W/T_0 .\quad}                       \tag{2}
\]
The second bound is uniform in the location of the interval, even at a very small odd probability. Sections 5–7 extend this to the normalized excited field and every log band J of the excited count \(S_m=\sum_{i>1}(\lambda_i/\lambda_1)^m\) below a fixed \(s_*<1\). They also give a two-sided bound for the second derivative of \(\log S_m\). Section 8 gives a test between sampled couplings.

These are estimates at physical couplings, but the four-volume W remains. For example the integral of the absolute log response restricted to a band of fixed width can still be as large as the bound \(C\sqrt W\). The threshold problem needs additional signed information.

**Conjectured** paper argument. **Source-claims** are the positive physical transfer of R388, the ordinary face estimate OS (1), and the one-level lower bound of OW §2. The latter serves only to bound the logarithmic normalization divided by m. The single-link electric convention is the unnormalized version of R92 §1. We derive the needed scalar inequalities, ordered moment estimate and matrix differentiation here. The PI suggested retaining the full second-derivative pair term to obtain the coefficient four.

**Evidence.**

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 709953430 "$N" | grep -E 'YM-(R(92|157|388)-|SEED71qvzx(o[suw]-|pr-))'
~~~

## 1. Scalar electric cost

On the site-invariant space the transfer is \(T=M D M\), with \(M=\exp(-t S_{\rm sp}/2)\) the spatial magnetic half weight. D is the restriction of the product of electric convolutions with kernel \(e^{-t(1-x\cdot y)}\). The single-link multiplier for representation dimension \(n=1,2,\ldots\) is
\[
 d_n(t)=2e^{-t} I_n(t)/t,\qquad
 I_n(t)=\sum_{k\ge0}\frac{(t/2)^{n+2k}}{k!(n+k)!}.
\]
Indeed integration against the character \(\sin(n\theta)/\sin\theta\) with radial weight \(2\sin^2\theta/\pi\), followed by division by n, gives \(e^{-t}(I_{n-1}-I_{n+1})/n\). The cosine coefficients and the last recurrence follow by expanding \(\exp[(t/2)(z+z^{-1})]\) on the unit circle. Products of these scalar multipliers commute with the site projection.

Use
\[
          r=\sqrt{t^2+n^2},\qquad e_n=r-t,\qquad w=t I'_n/I_n .
\]
The series gives \(t w'=r^2-w^2\) and \(w(0+)=n\). We claim
\[
      r-1\le w\le r-\Delta,\qquad \Delta=\frac{t^2}{2r(r+1)} .
\]
For the lower comparison \(t(r-1)'=t^2/r\le2r-1=r^2-(r-1)^2\). For the upper comparison \(t\Delta'\le2\Delta\), so
\[
 t(r-\Delta)'\ge t^2/r-2\Delta=2r\Delta
                       \ge r^2-(r-\Delta)^2 .
\]
For rigor start the scalar comparison at a positive \(\epsilon\). The positive part of any initial violation at the upper barrier cannot increase, by monotonicity of the right side on nonnegative arguments. Let \(\epsilon\downarrow0\). In particular
\[
 \begin{split}
 e_n-2 &\le t(\log d_n)'\le e_n-1,\\
 t^2(\log d_n)'' &=r^2-w^2-w+1
       \ge \frac{t^2}{r+1}-\Delta^2-r+\Delta+1
       \ge -2e_n.                                       \tag{3}
 \end{split}
\]
Here \(n^2/(r+1)\le2e_n\) and \(\Delta\le1/2\). For an upper bound, \(w\ge z=r-1/2-1/(8r)\). Indeed
\(r^2-z^2-tz'\ge 3/(4r)-1/(64r^2)+1/(8r^3)>0\) since \(n\ge1\), and \(z(0)<n\). Thus \(t^2(\log d_n)''=r^2-(w+1/2)^2+5/4\le3/2\).

Since \(e_n(ut)\ge e_n(t)/u\) for \(u\ge1\), integration also gives
\[
                 d_n(ut)/d_n(t)\ge u^{-2}e^{(1-1/u)e_n(t)},\qquad
                 d_n(2t)/d_n(t)\ge 2^{e_n(t)/2-2}.                \tag{4}
\]

## 2. Genuine normalized electric and magnetic moments

Let \(R=\bigwedge^2(D^{1/2}M)\), so \(A=R^*R\). The positive operator \(E=RR^*\) is the electric representation of the same two-copy problem. Define expectations \(\mathbb E_A,\mathbb E_E\) with states \(A^m/\operatorname{Tr}A^m,\ E^m/\operatorname{Tr}E^m\), respectively. In each expectation the same observable on each copy is combined symmetrically. At a set B of spatial links let \(\mathcal E_B\) sum \(e_{n_i}(t)\) over those links in **both** copies. These labels are measured by their commuting electric projections. For a set C of spatial faces let \(\mathcal M_C\) sum their prices on both copies.

We obtain
\[
 \mathbb E_E 2^{\mathcal E_B/2}\le 2^{4|B|}e^{a/m},\qquad
 \mathbb E_A e^{t\mathcal M_C/2}\le 2^{3|C|}e^{a/m}.                \tag{5}
\]
For any positive insertion F in the state of a positive operator P, Schatten Hölder gives
\[
 \frac{\operatorname{Tr}(F P^m)}{\operatorname{Tr}P^m}
   \le\left(\frac{\operatorname{Tr}[(P^{1/2}FP^{1/2})^m]}
                   {\operatorname{Tr}P^m}\right)^{1/m} .
\]
This means the trace of the m-th power in the numerator on the right. The proof groups one sandwich and \(P^{m-1}\). For \(P=E\) choose F to be the product of the electric ratios (4) over the designated links and both copies. The numerator becomes the exterior trace of the transfer with those electric couplings doubled. Indeed one may use \(R^* F R\) in the powered trace by cyclicity and equality of nonzero spectra. For unbounded F truncate by a scalar cap first. The sandwiches in the right representation are bounded above in positive order by the fully changed operator since the electric factors commute, and monotone convergence applies to the expectation. The full exterior trace is at most half the square of the changed ordinary partition, so one may even replace \(e^{a/m}\) in both bounds by \(\zeta^{-1/m}\). Increasing those electric prices' coefficients only decreases the ordinary partition integral. Divide by \(\operatorname{Tr}E^m=Z_m^2 e^{-a}\) and apply (4).

For \(P=A\), insert \(F=e^{t\mathcal M_C/2}\), equivalent to halving the selected spatial couplings at every time. Each ordinary ring ratio is at most \(2^{3m|C|/2}\) by OS (1) on the \(m|C|\) distinct faces. This proves both bounds in (5).

By OW §2, \(\lambda_2(T)/\lambda_1(T)\ge c_0>0\) and \(a/m\le C\). Taking logarithms after Jensen in (5) gives
\[
       \mathbb E_E \mathcal E_{\rm all}
        + t\mathbb E_A \mathcal M_{\rm all}\le C V .                \tag{6}
\]
More precisely using the first bound of (4) instead of the second at \(u=2\) gives \(\mathbb E_E \mathcal E_{\rm all}\le24V\log 2+2a/m\).
In fact the first term of (5) is an exponential tail for prescribed joint electric labels in the true odd state. It does not rely on independence of the link labels. For (6) in the running regime alone the elementary bound \(a\le Ctm\) in OU §3 suffices since \(t=O(\log m)\).

## 3. A matrix inequality for the change in the normalized state

Let X be the sum on the two copies and all links of \((\log d_n)'\) in the electric basis, \(X'\) its derivative, and \(Y=-\mathcal M_{\rm all}\) in the spatial basis. Then
\[
             R'=(XR+RY)/2,\qquad G'=m(\mathbb E_E X+\mathbb E_A Y). \tag{7}
\]
The first expression uses the two different sides of R. In particular no commutation between the electric and spatial costs is being assumed. For the second expression differentiate \(A=R^*R\) in \(\operatorname{Tr}A^m\) and cycle factors. By (3), (6), \(|G'|\le C W/t\). The ordinary identity \(g'=-E\mathcal S\) and OS (1) give \(|g'|\le CW/t\) and hence the first line of (1). For the differentiation estimates we also have
\[
                         m\mathbb E_E X'\ge -C W/t^2                \tag{8}
\]
directly from (3) and (6).

At a fixed t remove the scalar score by replacing \(R(t+s)\) by \(e^{\gamma s/2}R(t+s)\) with \(\gamma=-G'(t)/m\). This adds \(\gamma I\) to Y, leaves \(X'\) unchanged and fixes both \(G''\) and the normalized state as functions at the chosen point. In the following calculation use the shifted variables. Thus the trace \(Z=\operatorname{Tr}A^m\) has \(Z'=0\) at the point. Write \(B=R^*XR\). Direct differentiation gives
\[
 \begin{split}
 A'&=B+\tfrac12(YA+AY),\\
 A''&=R^*X'R+R^*X^2R+YB+BY+\tfrac14(Y^2 A+2YAY+AY^2),\\
 Z''&=m\operatorname{Tr}(A^{m-1}A'')
       +m\sum_{j=0}^{m-2}\operatorname{Tr}(A^j A' A^{m-2-j} A').
 \end{split}                                                        \tag{9}
\]

In the eigenbasis of A let p and q be eigenvalues at i and j, \(k=(p+q)/2,\ d=p^{m-1}+q^{m-1}\). These eigenvalues are positive since the magnetic multiplier is boundedly invertible and the electric multipliers are positive on the physical space. The left singular basis of R is complete by dense range. In that basis \(B_{ij}=\sqrt{pq}\,X_{ij}\). In \(\operatorname{Tr}(A^{m-1}(A''-R^*X'R))\), an unordered pair \(i\ne j\) contributes
\[
 \frac{p^m+q^m}{pq}|B_{ij}|^2+
 2d\operatorname{Re}(B_{ij}\overline{Y_{ij}})+kd|Y_{ij}|^2
                  \ \ge\ \frac d k |A'_{ij}|^2 .
\]
Indeed \(A'_{ij}=B_{ij}+kY_{ij}\), and the remaining coefficient is nonnegative by \((p-q)(p^m-q^m)\ge0\). A diagonal term contributes \(p^{m-2}|A'_{ii}|^2\). Combining with the last sum of (9) gives the lower bound
\[
 Z''-m Z\mathbb E_E X'
   \ge \sum_{i,j}2m\frac{p^m-q^m}{p^2-q^2}|A'_{ij}|^2
   \ge 4\left\|(A^{m/2})'\right\|_2^2.                             \tag{10}
\]
The sum is now over ordered indices, with equal arguments taken by continuity. For the first bound the two per-entry coefficients before multiplying by m are
\((p^{m-1}+q^{m-1})/(p+q)\) and \((p^{m-1}-q^{m-1})/(p-q)\). For the second, the derivative of the integer power uses coefficient \((p^{m/2}-q^{m/2})/(p-q)\). After interchanging p and q if needed, the scalar inequality is \(\tanh((m/2)x)\le(m/2)\tanh x\), \(x=\tfrac12\log(p/q)\ge0\), by concavity.

For justification in infinite dimension, at a fixed finite spatial volume the magnetic factors and their derivatives are bounded. On a compact positive coupling interval the series for \(I_n\) gives a bound \(C C_0^n/n!\) for \(d_n\). Equation (3) and \(tw'=r^2-w^2\) bound its logarithmic derivatives by polynomials in n on that interval. The single-link multiplicity is \(n^2\). Thus \(D^{1/2}\) and its first two derivatives, with any fixed polynomial insertion in the electric labels, are Hilbert–Schmidt, also after site projection. This proves the differentiations by summable bounds on the finite product. The left singular vectors with positive singular value are in the domain of the electric label powers by the range formula. The positive quadratic sums converge by the same Hilbert–Schmidt bounds and mixed sums by Cauchy. No derivative of an individual eigenvector was taken.

Since \(Z'=0\), divide (10) by Z to get
\[
                    4\|\Psi'\|_2^2\le G''-m\mathbb E_E X'.
\]
There is a stronger form. Let \(\Phi=E^{m/2}/\sqrt Z\), \(l=m/2\), \(x_{ij}=|\log(p/q)|/2\). In the first term below use entries in the eigenbasis of A. Keep the equal-argument ratio at one.
\[
  4\sum_{i,j}\frac{l\tanh x_{ij}}{\tanh(l x_{ij})}
                  |\Psi'_{ij}|^2+\|[X,\Phi]\|_2^2
                   \le G''-m\mathbb E_E X' .
\]
Indeed the displayed weight is exactly the ratio discarded in the second step of (10). In the first step the surplus per unordered pair before normalization is
\(m(p-q)(p^m-q^m)|X_{ij}|^2/(p+q)\) in the left singular basis. By the same tanh inequality this dominates \(2(p^{m/2}-q^{m/2})^2|X_{ij}|^2\), covering the commutator.

Together with (8) and \(g''=\operatorname{Var}\mathcal S\) this proves (1). In the commuting scalar-score case, the factor four is the ordinary relation between Fisher information and the squared speed of the square-root density.

## 4. Integration at fixed m

Integrating the second line of (1) uses \(G'(2T_0)-G'(T_0)\le C W/T_0\). Also
\[
 \int_{T_0}^{2T_0}\operatorname{Var}\mathcal S\,dt
                =g'(2T_0)-g'(T_0)\le C W/T_0 .
\]
For a finite interval I put \(f(x)=|I\cap[x,\infty)|\). It lies in \([0,|I|]\) and has almost everywhere derivative \(-1_I\). Thus
\[
 \int_{\{a\in I\}} |a'|^2\,dt
    =\int_{T_0}^{2T_0} f(a)a''\,dt
                          -[f(a)a']_{T_0}^{2T_0}.
\]
The time range on the left is the same. The chain rule is valid also for constant stretches at the endpoints since their derivative is zero almost everywhere. The last line of (1) and the endpoint estimates give (2). In particular if the log response is integrated over a union of selected bands, their actual total width can be used.

There is also a bound on changes of actual odd observables. For a bounded test F, fixed independently of the coupling, the derivative of its integral against the two-cut density is at most
\(2\sqrt{\operatorname{Var}_{|\Psi|^2}F}\,\|\Psi'\|_2\)
in absolute value, by centering and Cauchy. This estimate does not require a pointwise division by a vanishing determinant.

## 5. Conditioning on excitation

Let \(p_i=\lambda_i(T)^m/Z_m\), with multiplicity, \(S=S_m=(1-p_1)/p_1\), \(q_i=p_i/(1-p_1)\) for \(i>1\). The conditional law q excludes the vacuum. Use the ordered pair of indices \(i<j\) with weights
\[
                   w_{ij}=2p_i p_j/\zeta .
\]
Here each pair occurs once. The mass of pairs containing 1 is
\[
             \theta=\frac{2p_1(1-p_1)}{\zeta}
                          \ge \frac{2p_1}{1+p_1},\qquad
                         w_{1j}=\theta q_j .
\]
The spectrum of \(\Psi\) consists of \(\sqrt{w_{ij}}\). Hence at almost every coupling,
\[
 \frac{|\theta'|^2}{4\theta}
             +\theta\sum_{j>1}|(\sqrt{q_j})'|^2
       \le\sum_{i<j}|(\sqrt{w_{ij}})'|^2\le\|\Psi'\|_2^2 .          \tag{11}
\]
For the last inequality, ordered nonzero eigenvalues are locally Lipschitz by operator-norm perturbation, and differentiable almost everywhere simultaneously. For any finite collection of positive pair weights, include all ties at those levels, which are finite by compactness. Near a given t the chosen positive eigenvalues occur in isolated finite clusters. Ordering within an equal-value cluster at t does not change the sum of squared increments for that whole cluster. The Hilbert–Schmidt singular-value inequality for the sorted spectrum of \(\Psi\) therefore bounds the finite sum of squared derivatives, and increasing finite sums proves the result. For the first inequality, use the product rule on the \(1j\) block. In detail its squared increment between t and \(t+s\) equals the squared increment of \(\sqrt\theta\) plus \(\sqrt{\theta(t)\theta(t+s)}\) times the squared norm increment of \(\sqrt q\).

To justify the product rule without differentiating infinite sums termwise, restrict to a compact coupling interval. For a fixed finite list of pairs, its vector of square-root weights is absolutely continuous, and its derivative norm at almost every point is bounded by \(\|\Psi'\|_2\) by the preceding cluster argument. Integration followed by increasing the list gives the same local Lipschitz property for the full vector in \(\ell^2\). It is therefore absolutely continuous and differentiable almost everywhere in that Hilbert space. Equivalently the coordinate derivatives are square summable with locally bounded norm, and integrating them coordinatewise recovers the vector. The \(1j\) subvector has positive norm \(\sqrt\theta\), so normalization gives differentiation in \(\ell^2\) and a vanishing cross term, proving (11).

For every fixed \(s_*<1\), on \(0<S\le s_*\) we have \(2p_1-1\ge(1-s_*)/(1+s_*)\). The exact derivative identity
\[
            (2p_1-1)(\log S)'=(\log\zeta)'+(\log\theta)'
\]
follows by taking logs of \(2p_1(1-p_1)=\theta\zeta\). A log-S band J within this regime maps to an a-band of width at most \(|J|+\log 2\) since
\[
              a=-\log S+2\log(1+S)+\log\theta ,
              \qquad 2/(2+S)\le\theta\le1 .
\]
More precisely the first two terms together vary by at most \(|J|\) and \(\theta\ge2/(2+S)\ge2/3\). Thus (2), (11) imply
\[
 \boxed{\begin{split}
 \int_{\{t\in[T_0,2T_0]:\,\log S\in J\}} |(\log S)'|^2 dt
                         &\le C_{s_*}(1+|J|) W/T_0 ,\\
 \int_{\{t\in[T_0,2T_0]:\,0<S\le s_*\}}
                      \sum_{j>1}|(\sqrt{q_j})'|^2 dt
                         &\le C_{s_*} W/T_0 .
 \end{split}}                                                       \tag{12}
\]
These estimates apply for example at the sufficient threshold \(s_*=.030\) and on much smaller relative bands. The second controls a distribution even after dividing out the entire excited probability.

## 6. An arbitrarily narrow band of the actual excited count

The additive one in the first line of (12) can be removed. Write \(Q=T\) for the single-copy transfer in this section, and
\[
       \Lambda=\lambda_1(Q),\quad Z_e=\operatorname{Tr}Q^m-\Lambda^m,
              \quad L=\log Z_e,\quad u_i=\lambda_i/\Lambda .
\]
For any fixed \(s_*<1\), uniformly on \(0<S\le s_*\),
\[
       |L'|\le C W/t,\qquad
       L''\ge-C_{s_*}(g''+W/t^2),\qquad
               -(\log S)''\le C_{s_*}(g''+W/t^2).                  \tag{13}
\]
The last inequality uses the variance on the **same single ring** as the spectral weights.

### 6.1. Moments of the tail

Repeat the notation of (7)–(9) on one copy, with \(R=D^{1/2}M\), \(Q=R^*R\), X the single-copy electric score and Y the single-copy magnetic score. For either basis, the marginal of the odd state has eigenvalues \(p_i(1-p_i)/\zeta\) in the corresponding one-copy eigenbasis. For \(i>1\),
\[
                   p_i(1-p_i)/\zeta\ge p_1 q_i/2 .
\]
This follows from \(1-p_i\ge p_1\) and \(\zeta\le2(1-p_1)\). Thus the normalized thermal state restricted to the excited space is dominated in positive order by \(2/p_1\) times this marginal. In the electric representation its eigenvectors are the corresponding left singular vectors. Section 2 controls both normalized tail means. Differentiating the trace with the simple top term removed gives (7) with those tail expectations, proving the bound on \(|L'|\). Also the tail contribution of \(mX'\) is bounded below by \(-CW/t^2\).

The analogous full one-copy electric mean bound follows by (4)–(5) applied without the exterior product, now at normalization one. Consequently the full one-copy version of (10), retaining its positive slack before the last inequality, is bounded above after division by \(Z_m\) by \(g''+C W/t^2\). In that formula the scalar centering is chosen for the full state. For L choose instead the scalar centering that makes \(Z_e'=0\). Off-diagonal entries of \(Q'\) and all entries of B are unchanged by either shift.

### 6.2. Removing the top eigenvalue from the Hessian

Use the eigenbasis at the point of differentiation. Denote \(\lambda_i\) by p in a pair with the top eigenvalue \(\Lambda\), put \(k=(p+\Lambda)/2\), \(i>1\). In the second derivative of \(Z_e\), all terms with both indices strictly above 1 obey the same nonnegative pair estimate (10), apart from the already charged \(X'\). Only the top eigenvalue is subtracted, so this does not require simple excited eigenvalues.

For a mixed pair the term from the power differentiation is
\[
                   -\frac{2m p^{m-1}}{\Lambda-p}|Q'_{i1}|^2 .
\]
To see this subtract the derivative of \(\Lambda^m\) from the full power derivative in (9), using
\(\Lambda''=Q''_{11}+2\sum_{i>1}|Q'_{i1}|^2/(\Lambda-\lambda_i)\), obtained by differentiating the simple eigenvector equation on its orthogonal complement. The diagonal term from \(Q''_{ii}\), excluding \(R^*X'R\), contributes for this pair exactly
\[
       m p^{m-1}\left[\frac1k|Q'_{i1}|^2+
                    \left(\frac1\Lambda-\frac1k\right)|B_{i1}|^2\right].
\]
This is the one-sided version of the square completion in (10). Put
\[
   C_i=\frac{4}{\Lambda^2-p^2}|Q'_{i1}|^2+
                \frac{\Lambda-p}{\Lambda p(\Lambda+p)}|B_{i1}|^2 .
\]
Adding the last two displays gives exactly \(-m p^m C_i\). By the same calculation retaining both indices, the full pair before division by \(Z_m\) contributes \(m(\Lambda^m-p^m)C_i\). Thus the ratio of the loss in the normalized tail to the full positive term is
\[
          \frac{1+S}{S}\frac{u_i^m}{1-u_i^m}
                             \le\frac{1+s_*}{1-s_*}.
\]
This cancellation avoids an inverse separation in the **one-step** spectrum. All these full positive terms are paid together by the one-copy estimate in §6.1. This proves the second bound of (13). If \(b=-\log(1-p_1)=g-L\), then
\[
       b''=-p_1(\log S)''+p_1(1-p_1)((\log S)')^2 .
\]
This gives the last part of (13).

### 6.3. Integrated relative motion and field directions

Put \(y=-\log S,\ y_*=-\log s_*\), and fix \(s_{**}\in(s_*,1)\), \(y_{**}=-\log s_{**}\). Use a Lipschitz cutoff \(\chi\) increasing linearly from zero to one between \(y_{**}\) and \(y_*\), constant outside. In §4 integrate instead with
\(f(y)=\chi(y)|(-J)\cap[y,\infty)|\), where \(J\subset(-\infty,\log s_*]\).
The extra derivative term is bounded by \(C_{s_*,s_{**}}|J|\int_{y_{**}<y<y_*} |y'|^2 dt\), paid by (12) on this fixed transition band. On the support of f use (13) with \(s_{**}\), and \(|y'|\le C W/t\) by \(b'=p_1y'\) and (13). Taking \(s_{**}=(1+s_*)/2\) proves
\[
      \boxed{\quad
        \int_{\{T_0<t<2T_0:\ \log S\in J\}} |(\log S)'|^2dt
                         \le C_{s_*}|J| W/T_0 .\quad}              \tag{14}
\]

The second line of (12) also holds with the full Hilbert–Schmidt derivative of the normalized excited amplitude
\[
           V_e=(Q^{m/2}-\Lambda^{m/2}P_1)/\sqrt{Z_e}
\]
in place of the derivative of its eigenvalue list. Indeed \(P_1\) is the top projection of \(V_0=Q^{m/2}/\sqrt{Z_m}\), separated by at least \((1-\sqrt{s_*})/\sqrt{1+s_*}\) in this amplitude. Thus \(\|P_1'\|\le C_{s_*}\|V_0'\|_2\) by the differentiated eigenvector equation. On the two-copy space one has exactly
\[
 (P_1\otimes I)\Psi(P_1\otimes I)
                     =\tfrac12\sqrt{\theta}\ P_1\otimes V_e .
\]
This is the compression of each normalized antisymmetric eigenvector projector containing the first label, and explains the factor \(1/2\). Since \(\theta\ge2/3\), differentiating the normalized compression bounds \(\|V_e'\|_2\) by \(C_{s_*}(\|\Psi'\|_2+\|V_0'\|_2)\). The ordinary version of (10) and §4 pay the squared integral of both terms. This controls changes of the excited subspace and of the relative weights even if the total weight tends to zero.

## 7. Both signs of the relative curvature

There is a quantitative complement to (13). Set
\[
 x=\log S,\quad \alpha=p_1,\quad \beta_e=1-\alpha,\quad
 \mu=\max_{i>1} q_i,\quad
 \mathcal C(t,A_0)=\frac{2}{t^2}
                  \left(\sqrt{39W/4}+\sqrt{A_0}\right)^2 .
\]
Use \(\mathcal C=\mathcal C(t,a(t))\) unless another cap is specified. Then on \(S\le s_*<1\),
\[
 \boxed{\quad
     |x''|\le \frac{2(1+s_*)}{1-s_*}\big(G''+g''+2\mathcal C\big),
     \qquad
     \int_{\{T_0<t<2T_0:\ S\le s_*\}} |x''|\,dt
                   \le C_{s_*}W/T_0 .
       \quad}                                                     \tag{15}
\]
In particular (14) is accompanied by bounded total change of the slope on the selected region, including its downward and upward motion.

### 7.1. Exact subtraction

Use one-copy left singular vectors \(v_i\), and set
\[
 h_i=m\langle v_i,X'v_i\rangle,\qquad
 c_i=\frac{2m}{t^2}\langle v_i,\mathcal E_{\rm all}^{(1)}v_i\rangle,
 \qquad d_i=m C_i\quad(i>1).
\]
The superscript indicates one copy. Here \(h_i\ge-c_i\) by (3). For one-index quantities the subscript e denotes the \(q_i\) mean and the subscript ee denotes the conditional odd mean of the **sum on the two indices** given neither is the top. In particular
\[
 \bar c_-=\theta(c_1+c_e)+(1-\theta)c_{ee}\le\mathcal C.
\]
Indeed the improved lower barrier z in §1 gives \(t(\log d_n)'\ge e_n-13/8\). Use (4) with this improved exponent in place of 2, at \(u=1+\delta\), then use the powered comparison (5) on all \(6V\) link copies. With \(\log(1+\delta)\le\delta\) this gives
\[
  m\mathbb E_E\mathcal E_{\rm all}
          \le (1+\delta)(39 W/4+a/\delta).
\]
Take \(\delta=\sqrt{4a/(39W)}\).

Write \(D_g=g''-\alpha h_1-\beta_e h_e\),
\(D_G=G''-\theta(h_1+h_e)-(1-\theta)h_{ee}\). These are nonnegative by (9)–(10). In either one, the diagonal contribution is the variance of the uncentered logarithmic scores \(mQ'_{ii}/\lambda_i\) or the sums of these scores on each pair. The other contributions are the full positive unordered pairs of §6.2, with their respective normalizations. Let \(D_e\) be the variance with weights q plus only the off-diagonal terms internal to the excited sector, normalized by \(Z_e\).

The exact relations are
\[
 \begin{aligned}
 x''&=h_e-h_1+D_e-\sum_{i>1}(1+q_i)d_i,\\
 D_g&\ge\sum_{i>1}(\alpha-\beta_e q_i)d_i,\qquad
 D_G\ge\theta D_e .
 \end{aligned}                                                     \tag{16}
\]
For the first, the second derivative of L includes \(-\sum q_i d_i\), and that of \(m\log\Lambda\) includes \(+\sum d_i\). These are the two sides of the mixed pair in §6.2, each centered for its own trace. For the last bound take the entries of the odd operator between pairs \(1i,1j\) with \(i,j>1\). For \(i\ne j\) the derivative entry is \(\Lambda Q'_{ij}\) and the odd B entry is \(\Lambda B_{ij}\), by expanding the two by two minors and using the singular bases. Both eigenvalues are scaled by \(\Lambda\), so the bracket \(C_i\) of §6.2 with the two appropriate eigenvalues is invariant under this scaling. The coefficient, including the trace denominator, is multiplied by \(\Lambda^m Z_e/e^G=\theta\). For equal eigenvalues take the divided-difference limit of the full weighted term. For the diagonal entries, conditional variance on pairs containing 1 gives at least \(\theta\) times the excited variance, since the first score is a common shift. All statements use product bases at the point of differentiation and permit degeneracies.

### 7.2. The electric terms cancel on one side at a time

By (16),
\[
 \begin{aligned}
  \theta x''&\le G''-2\theta h_1-(1-\theta)h_{ee}
                                      \le G''+2\mathcal C,\\
  -(\alpha-\beta_e\mu)x''&\le (1+\mu)g''-\mu h_1-h_e
                                      \le(1+\mu)g''+\mathcal C/\theta .
 \end{aligned}                                                     \tag{17}
\]
In the second line use \((\alpha-\beta_e\mu)(1+q_i)\le(1+\mu)(\alpha-\beta_e q_i)\) before substituting \(D_g\). Since \(G''+\mathcal C\ge0,\ g''\ge0,\ \theta\ge2/3\) and \(\alpha-\beta_e\mu\ge(1-s_*)/(1+s_*)\), this proves the first half of (15). The majorant is nonnegative on the full interval. Integrate there using \(a/m\le C\), (1) and §4 for the second half. In particular the second line of (17) alone needs only the ordinary pressure curvature and an upper bound on a.

## 8. Certifying a coupling interval with finite precision

Here is a one-sided use of the two estimates. It only requires ordinary pressure at additional midpoints. No numerical value of the OW constant is needed. Denote endpoint linear interpolation over an interval I by \(\ell_I\), and put
\(\Delta_I P=(\ell_I P-P)(\operatorname{mid}I)\).
If P is convex then \(0\le\ell_I P-P\le2\Delta_I P\) throughout I, by concavity of the gap.

### 8.1. The mismatch and excited-count tests

Write \(C(A_0)=t^2\mathcal C(t,A_0)\), independent of t. Fix a desired upper bound \(\zeta_*\) on the mismatch and take a cap \(A_0>\log(2/\zeta_*)\). Put
\[
          b(t)=\min(a(t),A_0),\qquad
          P_a(t)=2g(t)-C(A_0)\log t .
\]
Both \(P_a\) and \(P_a-b\) are convex. Indeed \(a''\le2g''+\mathcal C(t,a)\) by (10) and §7.1, so the claim holds on the uncapped intervals. Globally \(P_a-b\) majorizes \(P_a-A_0\) with equality on the capped set. Equivalently, taking the minimum adds only downward slope jumps to b at a switch. This last argument is elementary on compact intervals since a is real analytic there, so a level either holds identically or has finitely many roots. Thus
\[
              b(t)\ge\ell_I b(t)-2\Delta_I P_a .                  \tag{18}
\]
If the right side stays above \(\log(2/\zeta_*)\), the whole interval passes. Take \(\zeta_*=1/18\) for the mismatch criterion of PR. The cap can equivalently be implemented by replacing \(\zeta\) by \(\max(\zeta,2e^{-A_0})\) before taking the log.

To test \(S\le s_0\), for example \(s_0=.030\), take \(s_0<s_*<1\). First use (18) at \(\zeta_*=s_* /(1+s_*)\). This establishes \(S\le s_*\) since \(H\le p_1\). This preliminary test is deliberately loose. For example \(s_*=1/2\) has ample slack at \(s_0=.030\) because \(\zeta\le1-p_1^2\). Fix \(0<s_-<s_0\) and put
\[
 \begin{aligned}
    X_0(t)&=\max(\log S,\log s_-),\qquad
    A_1=\log((1+s_-)^2/s_-),\\
    P_x(t)&=\frac{2(1+s_*)}{1-s_*}
                     \big(g(t)-C(A_1)\log t\big).
 \end{aligned}
\]
On the region \(s_-\le S\le s_*\), \(a\le A_1\) follows from §5 and \(S<1\). By the second line of (17), \(P_x+X_0\) is convex throughout the certified interval. The lower clip adds only upward slope jumps. Here \(S\) is real analytic by simplicity and isolation of the positive top eigenvalue, locally using its resolvent projection. Consequently
\[
          \boxed{\qquad
             \log S(t)\le X_0(t)\le\ell_I X_0(t)+2\Delta_I P_x .
                       \qquad}                                    \tag{19}
\]
It suffices to use endpoint upper bounds in (19) and endpoint lower bounds in (18). No coupling derivative is required as data. In (19) one can read the upper bound from \(1-p_1\) with fixed absolute precision proportional to the desired log precision, with constants depending on the fixed guards. This uses the Lipschitz function \(\max(\log(z/(1-z)),\log s_-)\) on \(0\le z\le s_*/(1+s_*)\) with its continuous endpoint value. On a certified interval one may intersect the input enclosure with this range. PR §1 gives such point enclosures by summing a lower list and charging all missing mass. The ordinary g enclosures come from the relative partition interval of X. At rational t only ordinary directed arithmetic and finite contractions are needed. The PI suggested clipping the relative test to avoid a rare-probability precision requirement.

### 8.2. Query count and limits

On \([T_0,2T_0]\), bisect whenever a needed doubled convex midpoint gap exceeds \(\epsilon\), \(0<\epsilon<1\). One may test both P functions in advance since they are convex everywhere, even where (19) is not yet available. Directed midpoint-gap enclosures of width \(\epsilon/4\) suffice if the rule is to bisect when the upper bound exceeds \(\epsilon\). For an interval of length l, \(\Delta_I P\le l(P'(\sup I)-P'(\inf I))\). The total slope variation of the two convex functions is \(O((W+A_0+A_1)/T_0)\) by OS and the bounds on \(g'\), with a constant depending on \(s_*\). This gives at depth j at most
\[
                \min(2^j,C_{s_*}(W+A_0+A_1)2^{-j}/\epsilon)
\]
splits. Summing over depths, including children and midpoint calls, costs
\[
             O_{s_*}\!\left(1+\sqrt{(W+A_0+A_1)/\epsilon}\right)   \tag{20}
\]
point evaluations. At the leaves compare (18) and, where authorized by (18), (19) with the requested thresholds. With directed endpoint widths at most \(\epsilon\), a uniform passing margin exceeding \(2\epsilon\) in both clipped log tests suffices. Failure to certify is inconclusive unless a point actually violates the test. Cost (20) counts queries, and each one can still involve a prohibitively large matrix.

For comparison the fixed absolute purity test alone has a shortcut. Write \(K=-\log H=2g-g_{2m}\) with \(g_{2m}=\log Z_{2m}\) at this same spatial box. Ordinary convexity already gives
\[
             \ell_I K-4\Delta_I g\ \le K\le\
                              \ell_I K+2\Delta_I g_{2m}.
\]
The relative estimates above address small mismatch and the count with the vacuum removed. A cap tracking a very small desired probability enters (20) logarithmically inside the square root. The bit precision of the underlying probability enclosure must still increase with that cap.

These results give a way to cover fixed-box coupling intervals from directed point estimates. They do not supply a passing point, compare different m, or prove the continuum threshold.
