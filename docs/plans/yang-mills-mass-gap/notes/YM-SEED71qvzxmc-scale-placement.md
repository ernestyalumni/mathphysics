# YM-SEED71qvzxmc. Placement from local frames at every frequency

## Result

Use unit quaternions on a four-dimensional periodic lattice, with integer periods \(b\le N_i\le2b\), and set
\[
 \begin{gathered}
 L=\log t,\quad\lambda=t^{-1/2},\quad b\asymp t^\alpha,\quad
 r=t^{-\gamma},\quad M\asymp t^\nu,\\
 \tfrac12<\alpha<1,\qquad
 \alpha-\tfrac12<\gamma<\tfrac\alpha2,\qquad
                             2\gamma<\nu<\alpha .                  \tag{1}
 \end{gathered}
\]
All inequalities have fixed power margins. Constants can be uniform on compact sets with these margins. The notation \(\lesssim_L\) allows a fixed power of L. In particular, up to any such logarithmic factors,
\[
       b^{-1}\ll\lambda\ll r,\qquad b\lambda r\ll1,\qquad
              br^2\gg1,\quad M r^2\gg1,\quad M/b\ll1 .             \tag{2}
\]

Suppose a periodic field U has the following properties.

1. Each straight rectangular boundary of larger side n, with sides up to their periods on the lift, has chord to identity at most \(C L^C\lambda(\sqrt n+nr)\).
2. Around every site x there is a lifted cube of M steps in each direction, with x at its center up to rounding, and a **single** local frame in that cube. In this frame write the internal links as \(e^{B_{y,i}}\), with principal logarithms. Every straight run inside it of length \(n\le\lceil r^{-2}\rceil\) has chord to identity at most \(C L^C\lambda\sqrt n\). Also, after a scalar taper equal to one through distance \(M/4\) from x and zero from \(M/3\), the array extended by zero to the large torus satisfies
   \[
        \|\Delta_s B^{\rm tap}\|_\infty\lesssim_L\lambda (s+r)
                                    \quad\hbox{at every band s}.   \tag{3}
   \]
   It suffices to take any fixed taper supported as stated, valued in \([0,1]\). The \(\Delta_s\) are specified below. The frames may differ between cubes.

**Claim.** After wrapping signs, the array can be written
\[
 U'_{x,i}=g_xe^{v_{x,i}} e^{a_i}g_{x+i}^{-1},\qquad
 g_0=1,\quad d^*v=0,\quad \sum_x v_{x,i}=0 ,
\]
where \(d k_{x,i}=k_x-k_{x+i}\) denotes the ordinary site difference. The angle and field bounds are
\[
 \boxed{\begin{aligned}
  &\max_i N_i|a_i|\le.54\pi,\qquad b\,\operatorname{dist}(a,\mathcal C)=o(1),\\
  &\|v\|_\infty\lesssim_L\lambda,\qquad
              \|\Delta_s v\|_\infty\lesssim_L\lambda(s+r).
 \end{aligned}}                                                    \tag{4}
\]
The cone \(\mathcal C\) consists of collinear angular tuples. In particular (4) puts the links inside the two transverse cutoffs of SEED71qvzxma (20).

## Labels and evidence

**Conjectured**, pending independent review. This is a deterministic deduction conditional on the periodic grid and linear multiplier results of R379–R380. The two hypotheses above are needed for the same U. No probabilistic independence is assumed.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 70cfabb14 "$N" | grep -E '/YM-(R(351|373|379|380|404)-|SEED71qvzx(i|ma)-)'
~~~

### 1. Bands and bounds on the initial field

Let \(\rho(p)^2=\sum_i |1-e^{\mathrm i p_i}|^2\). Use the scalar cutoff \(C_s\) of R379 §3, smooth in \(\rho/s\), one through 2 and zero from 4 on this argument. Begin at \(s_{\min}=1/(4b)\), with \(\Delta_{s_{\min}}=C_{s_{\min}}\) the constant projection. Double s until \(s\ge 2\), setting \(\Delta_s=C_s-C_{s/2}\) after the first band. Thus the nonconstant supports are contained in \(s\le\rho\le4s\), and the bands sum to identity. Let \(\Pi\) be ordinary mean-zero co-closed projection and \(\Pi_0\) the same with constants restored. For each band the counting kernels of \(\Delta_s\) and \(\Delta_s\Pi_0\) have first norm \(O(1)\) and satisfy
\[
     |K_s(y)|\le C_Js^4(1+s\,\operatorname{dist}(y,0))^{-J},\qquad
       |d K_s(y)|\le C_Js^5(1+s\,\operatorname{dist}(y,0))^{-J}
                                                                    \tag{5}
\]
for each fixed J by the shell proof of R379 (8). Distance uses maximum circular coordinate difference. The bounds include the finitely many lowest frequencies. In particular a band-limited element \(f_s\) obeys \(\|d f_s\|_\infty\le C s\|f_s\|_\infty\) by an enlarged cutoff. All such scalar kernels commute with shifts and differences.

Put \(A_s=\sqrt s+r,\ D_s=s+r\). The initial grid gives
\[
        U'=P^{-1}(e^u A^0)P,\qquad A_i^0=e^{a_i^0},
           \qquad \|\Delta_s u\|_\infty\lesssim_L\lambda A_s .      \tag{6}
\]
Here \(P^{-1}(\cdot)P\) uses the two endpoints of each link. For details, choose wrapping signs so the four based handles have log norms at most \(.53\pi\). Divide these logs by their periods to obtain \(a_i^0\). The full-period rectangles cost \(O_L(\lambda(\sqrt b+br))=o(1)\), so \(b\,\operatorname{dist}(a^0,\mathcal C)=o(1)\) by R379 (4). The comparison field \(A^0\) has rectangle bound \(O_L(\lambda n^2(b^{-3/2}+r/b))\), admissible under hypothesis 1. Apply the nested periodic grid R379 §2 and R404 (20). At scale q from \(2b\) down to one, the increments in discrepancy per unit length are \(O_L(\lambda(q^{-1/2}+r))\). The \(O(L)\) summation is allowed, and the total squared denominator loss is \(O_L(\lambda^2(b+b^2 r^2))=o(1)\). These estimates prove the bound of the same form on the discrepancy per length at each scale.

Through length \(n_0=\lceil r^{-2}\rceil\), a straight run in this grid differs from the corresponding power of \(A_i^0\) by \(O_L(\lambda\sqrt n)\). Indeed on scales \(q\le Cn_0\) each exchange in R380 (5) costs \(O_L(\lambda\sqrt q)\), geometrically summable. This applies to all subintervals. As in SEED71qvzxi §2, rotate away \(A_i^0\) starting at one endpoint. On splitting a run into consecutive children with chord differences \(E_1,E_2\) from one, the difference between the parent chord vector and the sum of the child chord vectors is \(E_1 E_2\). Dyadic splitting and the single-link Taylor error cost \(O_L(n\lambda^2)=o(\lambda\sqrt n)\) together by (2).
Undo the rotations by partial summation, with variation \(O(n/b)\). For longer intervals subdivide into lengths at most \(n_0\). The ordinary component sums of u over intervals parallel to that link direction are therefore \(O_L(\lambda(\sqrt n+nr))\) on every line. Apply (5) by partial summation on blocks of length \(\lceil1/s\rceil\) or shorter at the end. The sum of all absolute endpoint weights and within-block differences is \(O(s)\) by (5), since each line has \(O(1+sR)\) endpoints in any interval of length R. At the lowest band a full period can be used. This proves (6).

### 2. Products containing a site gradient

We first record two estimates for maximum norms. Use a parameter \(R>0\) for field sizes and a number \(r_*>0\), and put \(A_s^*=\sqrt s+r_*\). Suppose site functions f and g have every band bounded by \(O_L(R A_s^*/s)\). Fixed-size vector or matrix entries and products can be treated component by component. Then
\[
    \|\Delta_s\Pi_0(f\,d g)\|_\infty
                       \lesssim_L R^2(1+r_*^2/s).                 \tag{7}
\]
Crucially the left factor is the **same site function** on every direction at a site. The estimate holds also for the mean.

To prove (7), expand into the \(O(L^2)\) pairs of bands. The maximum q of the two input scales is at least \(c s\) if the pair contributes, by the triangle inequality of the chord frequencies, including addition modulo the periods. If f has the larger scale, bound its band by \(O_L(R A_q^*/q)\) and the differentiated factor by \(O_L(R A_q^*)\). In the other order use the exact product identity
\[
             f_x(dg)_{x,i}=d(fg)_{x,i}-(d f)_{x,i}g_{x+i}.
\]
The projected output of the first term vanishes. Apply the same bound to the other term with the roles reversed. This proves (7).

For a product of a site coefficient f and an ordinary link field Z with \(\|\Delta_s Z\|_\infty\lesssim_L R D_s\), suppose also that \(\|f\|_\infty\le H\). With or without \(\Pi_0\), the band at s costs at most
\[
               O_L\!\left(H R D_s+
                   R^2\max_{q\ge c s}\frac{A_q^* D_q}{q}\right).
                                                                    \tag{8}
\]
Here and below maxima use the available scales. If both inputs have scale \(O(s)\), use H and the band bound of Z. Otherwise the two input scales must be comparable to each other, by the reverse triangle inequality of the chord frequencies and the support condition. Then multiply their two bounds. This proves (8).

A way to check the f hypothesis in (7)–(8) is to use
\[
 |f_y-f_x|\lesssim_L R(\sqrt n+r_* n),
          \qquad n=\operatorname{dist}(x,y),\qquad
                 \|f\|_\infty\lesssim_L R(\sqrt b+r_* b) .         \tag{9}
\]
Indeed (5) and the zero sums at nonconstant bands give the required estimate directly. Conversely the band estimates imply (9) upon summing \(\min(1,sn)\) times each band bound, separating at \(1/n\). In particular the hypotheses pass to uniformly Lipschitz functions vanishing at zero on the relevant range. Constant shifts are harmless when only nonconstant bands are needed.

### 3. Projecting the initial grid before solving the gauge equation

We claim the stronger estimate
\[
             \|\Delta_s\Pi_0 u\|_\infty\lesssim_L\lambda D_s.      \tag{10}
\]
For \(s<r^2\) this follows from (6), using the bounded localized projection on an enlarged shell and the identity on constants. Take \(s\ge r^2\) and fix x. The local frame in its cube still exists for \(U'\), since the wrapping signs on a lifted cube are site gauges. Denote by k the relative frame, so
\[
              e^{u_{y,i}}A_i^0=k_y e^{B_{y,i}} k_{y+i}^{-1}.
\]
We first remove the angular drift on the lifted cube. For the site y let \(Q_y=\prod_i(A_i^0)^{y_i-x_i}\) in that order and put \(\ell_y=Q_y k_y\). By the full-handle estimate in §1,
\[
 \chi_0=\max_{i,j}|A_i^0 A_j^0-A_j^0 A_i^0|
                           \lesssim_L\lambda r/b,\qquad
               |Q_y A_i^0 Q_{y+i}^{-1}-1|\le C M\chi_0 .
\]
The first bound uses \(br^2\gg1\). The second exchanges one factor at a time, also for negative powers. For a run of length \(n\le n_0\) the two product estimates show that the endpoint values of \(\ell\) differ by at most \(O_L(\lambda\sqrt n)+C n M\chi_0=O_L(\lambda\sqrt n)\), since \(M/b\ll1\). Subdivide and use coordinate paths in the cube. For two sites at maximum distance n we obtain
\[
 |\ell_y-\ell_z|\lesssim_L\lambda(\sqrt n+r n),\qquad
 |\operatorname{Ad}(Q_y^{-1})-\operatorname{Ad}(Q_z^{-1})|\le C n/b .
\]
In particular the nearest-neighbor differences of \(\ell\) cost \(O_L(\lambda)\). For the second estimate a step in the ordered word changes the product by \(O(1/b)\), independently of commutation.

Extend \(\ell\) and \(S_y=\operatorname{Ad}(Q_y^{-1})\) as quaternion and matrix arrays by tapering their differences from their values at x, then adding those values back. Take a scalar taper equal to one through distance \(M/4\) and zero from \(M/3\), with first differences \(O(1/M)\). The same moduli hold on the entire torus, since for \(\ell\) the taper term costs at most \(O_L(\lambda(\sqrt M+rM)\min(1,n/M))\), and for S it costs \(O((M/b)\min(1,n/M))\). The nonconstant parts have buffers of order M. Both arrays are bounded. Use (9) for \(g=\ell-\ell_x\) with \(r_*=r\), and for all bounded Lipschitz functions of the pair \((S,\ell)\) on the relevant bounded set with
\[
                         r_*=r+(b\lambda)^{-1}.
\]
In the latter case \(\lambda b r_*\ge1\) pays even for the mean.

Through distance \(M/5\), expansion in imaginary parts gives
\[
   u_{y,i}=S_y\left[\operatorname{Im}\big((d\ell)_{y,i}\ell_y^*\big)
                     +\ell_y B^{\rm tap}_{y,i}\ell_y^*\right]
                   +O_L(\lambda^2+M\chi_0).                         \tag{11}
\]
Indeed \(\ell_y e^{B_{y,i}}\ell_{y+i}^{-1}\) equals \(Q_y e^{u_{y,i}}Q_y^{-1}\) up to chord \(C M\chi_0\). The star is quaternion conjugation. In the gradient term replacing \(\ell_{y+i}^*\) by \(\ell_y^*\) leaves the imaginary part unchanged. In the B term it costs \(O_L(\lambda^2)\). Outside the inner region use the bounded arrays already defined. By (5) the row cost of modifying the arrays outside this region in \(\Delta_s\Pi_0\) at x is \(O_J((sM)^{-J})\). Take J sufficiently large using the power margin for \(Mr^2\).

The gradient term in (11) has the form in (7) with f given by the map \(h\mapsto S_y\operatorname{Im}(h\ell_y^*)\), common to all directions, and g as above. In (7) keep the two different scale factors. Its proof gives
\[
            O_L\left(\lambda^2\max_{q\ge c s}
                      \frac{(\sqrt q+r_*)(\sqrt q+r)}{q}\right)
                = O_L(\lambda^2+\lambda/(br))=o(\lambda r).
\]
Indeed \(q\gtrsim r^2\). This use of the rotated field \(\ell\) on the differentiated side avoids a possible cost \(1/(b^2r^2)\), which (1) would not always absorb. For the B term apply (8) with \(H=O(1)\) to the entries of the map \(B\mapsto S_y(\ell_y B\ell_y^*)\). For \(q\gtrsim r^2\),
\[
  \lambda^2 A_q^* D_q/q
       \lesssim \lambda^2(1+r/\sqrt q+r^2/q)
                           +(\lambda/b)(1+r/q)
       \lesssim \lambda^2+\lambda/(b r)
       =o(\lambda r)
\]
with strict power margins. This proves (10) uniformly at x. The cutoff and the frame can be different for every x.

### 4. The linear inverse

Use a mean-zero imaginary quaternion site field k, a mean-zero co-closed link field v, and a constant link tuple w, now seeking
\[
          e^{u_{x,i}}=e^{k_x}e^{v_{x,i}}e^{w_i}
                      e^{-\operatorname{Ad}(A_i^0)k_{x+i}}.         \tag{12}
\]
At zero the linear map from \((k,v,w)\) to the source is
\[
 \mathcal M(k,v,w)_{x,i}=q_{x,i}+v_{x,i}+w_i,\qquad
 q_{x,i}=k_x-\operatorname{Ad}(A_i^0)k_{x+i}.
\]
On a nonzero frequency p let \(\sigma_i=1-e^{\mathrm i p_i}\), \(H_i=I-e^{\mathrm i p_i}\operatorname{Ad}(A_i^0)\). The inverse for a source Y has k multiplier
\[
       J=(\sigma^* H)^{-1}\sigma^*,\qquad
                  v\text{ multiplier } I-HJ .
\]
The zero mode gives w by the mean. Invertibility follows as in R373 §1 since the perturbation of \(\rho^2 I\), divided by \(\rho^2\), costs at most \(1.06\pi/4<1\) on nonzero modes by the angle cap and the first nonzero circular frequencies. On a nonconstant band s the J operator costs \(O(1/s)\) in maximum norm, and the v multiplier differs from \(\Pi\) at cost \(O(1/(bs))\). Indeed at \(\rho\gg1/b\) the symbols have those bounds with \(C_j s^{-j}\) extra for j derivatives by the inverse rule. For the second one subtract the zero-angle expression and use \(|a^0|\le C/b\). Apply the smooth shell argument of (5) with an enlarged band.
The finitely many lowest modes at \(\rho\le C'/b\) have the same bounds by the angular margin, with constants depending on \(C'\).

Consequently if
\[
 \|\Delta_s Y\|_\infty\le Z A_s,\qquad
 \|\Delta_s\Pi_0 Y\|_\infty\le Z D_s,
\]
the outputs of \(\mathcal M^{-1}\) satisfy
\[
 \|\Delta_s k\|_\infty\le C Z A_s/s,\qquad
 \|\Delta_s v\|_\infty\le C Z D_s,\qquad
 |w|\le C Z r .                                                   \tag{13}
\]
Here \(A_s/(bs)\le C(b^{-1/2}+r)\le C' r\) by \(br^2\gg1\). Each multiplier acts directly on the corresponding band of Y. There is no accumulation over bands in (13).

### 5. Solving the nonlinear equation

Take the closed convex set where the three bounds in (13) hold with \(C Z\) replaced by \(R=\lambda L^J\), J a sufficiently large fixed number. Then
\[
 \|k\|_\infty\le C Rbr,\qquad
 \|d k\|_\infty+\|q\|_\infty+\|v\|_\infty\le C R,\qquad
 \|q-d k\|_\infty\le C Rr .
\]
For these estimates sum the bands, using \(Lr=o(1)\) and the angle cap. In particular all the exponents in (12) are small uniformly. The logarithm of its right side has the expansion
\[
 \begin{aligned}
 \log\big(e^{k_x}e^{v_{x,i}}e^{w_i}e^{-k_x+q_{x,i}}\big)
   &=\mathcal M(k,v,w)_{x,i}+\mathcal N_{x,i},\\
 \mathcal N_{x,i}
   &=(L_{k_x}-I)q_{x,i}
     +(\operatorname{Ad}(e^{k_x})-I)(v_{x,i}+w_i)+O(R^2).
 \end{aligned}
\]
Here \(L_k=(e^{\operatorname{ad} k}-I)/\operatorname{ad} k\) with its continuous value at zero. At fixed \(k_x\) use Taylor expansion in the three small entries \(q,v,w\) only. The base product is identity and the derivative on q is \(\operatorname{Ad}(e^{k_x})L_{-k_x}=L_{k_x}\). Thus both coefficient matrices vanish at zero, are Lipschitz on the relevant range and are common to all link directions.

By (9) both coefficients have the k band bounds up to logarithms and cost \(H=C Rbr\) in maximum norm. The term with \(q-dk\) and the quadratic remainder cost \(O(R^2 b r^2)\) in maximum norm since \(br^2\gg1\). The term with \(v+w\) costs \(O_L(R^2 b r D_s)\) in each band, with or without projection, by (8) with \(r_*=r\) since
\[
                       \max_q A_qD_q/q\le C(1+b r^2).
\]
For \((L_k-I)dk\) use (7) to obtain \(O_L(R^2(1+b r^2))\) after projection. Without projection, if both input scales are \(O(s)\), bound the coefficient by H and the differentiated factor by \(C R A_s\) per pair. Otherwise the two scales are comparable at a larger q and their product costs \(O_L(R^2 A_q^2/q)\). Summing the bounds gives
\[
    \|\Delta_s \mathcal N\|_\infty\lesssim_L R^2 b r A_s,\qquad
    \|\Delta_s\Pi_0\mathcal N\|_\infty\lesssim_L R^2 b r D_s .       \tag{14}
\]

Apply \(\mathcal M^{-1}\) to \(u-\mathcal N\). Equations (6), (10) and (13) give at most half the three allowed bounds for the u contribution once J is large. By (14) the corresponding ratios for \(\mathcal N\) are \(O_L(R b r)=o(1)\), by a strict power margin. This continuous self-map of a finite-dimensional nonempty compact convex set has a fixed point by Brouwer. It solves (12) because the logarithm is taken near one.

Set \(a_i=\log(e^{w_i}A_i^0)\). The angular displacement costs \(O(Rr)=o(1/b)\), which preserves the required cap and distance to \(\mathcal C\). Undo the grid and pin at zero by common conjugation, preserving v's bounds. This proves (4). Finally use a smooth cutoff equal to one on \(\rho_\infty<r\), supported in \(\rho\le 4r\). Its application to v costs \(O_L(\lambda r)\) by (4). The sharp rectangular projector on these low frequencies costs at most \(CL^4\) by R379 §3. Thus \(b\|v_L\|_\infty=o(1)\) and \(r^{-1}\|v_H\|_\infty=o(1)\). This is the interior required by SEED71qvzxma (20).

## Checks and limits

The first draft used the two unrotated frame factors at the same worst-case angular size. Independent readers caught the resulting power loss. The ordered rotation in §3 allows different moduli for the two factors and the resulting bound was checked again on paper.

**GAP.** This proof uses the ordinary projected gradient identity only on the term with a direction-independent coefficient matrix. The separated raw and projected bounds in (14) are both needed. The chart-entry conclusion still requires the two input events at the same field, and the iteration to a thermal bound needs the pressure and entropy steps. No numerical experiment or continuum claim is made.
