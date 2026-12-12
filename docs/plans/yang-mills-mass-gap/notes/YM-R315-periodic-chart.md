# YM-R315 | A periodic frame from small plaquette chords

## Result

Take the periodic four-dimensional lattice with integer sides \(b\le N_i\le2b\), \(b\ge3\), and \(W=\prod_i N_i\). Use unit quaternions \(U_{x,i}\) on the positive links and their inverses on reversed links. All group distances in the estimates below are Euclidean chord distances. Let
\[
     \delta=\max_p |U_p-1|,\qquad \rho=b^2\delta ,
\]
where \(p\) runs over elementary plaquettes. For \(\rho\le c_*\) with an absolute \(c_*>0\), the following hold after a choice of center signs. One can use **any** signs putting the four based handles in the angle cap through \(0.53\pi\). In particular this covers the weight support of YM-R162. In both representations below \(U\) means the **signed** field
\[
 U_{x,i}=\varepsilon_i^{{\bf1}_{x_i=N_i-1}}U^{\rm orig}_{x,i},
                      \qquad\varepsilon_i\in\{-1,+1\}.
\]
Reinsert those signs to recover the original field.

1. Write \(H_i\) for the straight handles based at zero with the chosen signs, \(a_i^0=N_i^{-1}\log H_i\) in the principal logarithm and \(A_i^0=e^{a_i^0}\). Signs can always be chosen to give \(|N_i a_i^0|\le\pi/2\). There is a periodic unit quaternion field \(P_x\), \(P_0=1\), for which
\[
     P_x U_{x,i}P_{x+i}^{-1}=e^{u_{x,i}} A_i^0,\qquad
     \|u\|_\infty\le C_0 b\delta .                               \tag{1}
\]
The entire path \(U_{x,i}(\tau)=e^{\tau u_{x,i}} A_i^0\), \(0\le\tau\le1\), has plaquette chords at most \(12\delta\). All straight coordinate loops in direction \(i\) in the positive orientation on that path are within \(2C_0\rho\) of \(H_i\). Section 1 proves this part independently.

2. There is a representation in the ordinary transverse chart of YM-R162 (3),
\[
      U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,
       \qquad \sum_x v_{x,i}=0,\qquad D^*v=0,                    \tag{2}
\]
where \(a_i,v_{x,i}\) are imaginary quaternions, \(D_i f(x)=f(x)-f(x+i)\) and \(d\) denotes the ordinary exterior difference on links. The bounds are
\[
\begin{aligned}
  \max_i N_i|a_i| &\le0.54\pi,\qquad
     \max_i N_i|a_i-a_i^0|\le 4 C_4\rho,\\
  \max_{i,j}|a_i\times a_j|&\le C_2\delta,\qquad
        b\max_i|a_i-\widetilde a_i|\le\sqrt{2 C_2\rho},\\
  \|v\|_2&\le C_1 b\rho,\qquad
        \|v\|_\infty\le C_4 b\delta,\qquad \|v\|_4\le3 C_4\rho,\\
  \|dv\|_\infty&\le C_5\delta,\qquad
       \|\nabla v\|_2=\|dv\|_2\le10 C_5\rho .
\end{aligned}                                                   \tag{3}
\]
Here \(\widetilde a_i\) are collinear with \(|\widetilde a_i|=|a_i|\). The gradient \(\nabla v\) lists all first differences of every component. Norms are unnormalized sums over the indicated cells, using one orientation of each cell and Euclidean norms in color. In particular \(\|dv\|_2=o(1)\) when \(b^2\delta=o(1)\).

One conservative choice of constants is
\[
 \begin{aligned}
 C_0&=50000,\quad C_1=640 C_0,\quad C_2=5+C_1,\quad C_3=12+2C_2,\\
 C_4&=8\cdot512^2 C_1+C_3,\qquad C_5=C_3+33 C_4,\qquad
 c_*=\min\{ C_0^{-2},(400 C_4)^{-1}\}.
 \end{aligned}                                                  \tag{4}
\]
The path assertion alone needs only \(\rho\le C_0^{-2}\). No logarithmic smallness factor is required.

## Labels

**conjectured**. Deterministic paper argument for the chart in YM-R162. The periodic averaging, path construction and continuation are proved below. No probability estimate, measurement or formal replay.

## Evidence

### 1. A periodic average of transports

Multiplying every wrapping link of a chosen direction by \(-1\) leaves every plaquette unchanged and changes the sign of just its corresponding based handle. One of the sixteen sign patterns ensures \({\rm Re}\,H_i\ge0\) in every direction. More generally take any pattern for which all handle angles are at most \(0.53\pi\). Use \(U\) for this signed field.

On the universal lattice lift, swapping two successive signed steps of different coordinate directions changes a transport by at most \(\delta\). This follows by the elementary face identity and invariance of the chord under left or right multiplication and inversion. For the opposite signs the elementary face is translated, inverted or conjugated as necessary. Adjacent inverse steps cancel exactly. Exchanging two whole handle runs based at zero therefore gives
\[
       |H_iH_j-H_jH_i|\le N_iN_j\delta\le4\rho .
\]
For quaternions \(p,q\) the chord \(|pq-qp|\) is \(2|{\rm Im}\,p\times{\rm Im}\,q|\). On the chosen cap \(\sin r/r\ge1/2\), including its limiting value at zero. In passing from \({\rm Im}\,H_i\) to \(a_i^0\), the multiplier is at most \(2/N_i\). Using the bound \(N_iN_j\delta\) before replacing the lengths by \(2b\), we get \(|a_i^0\times a_j^0|\le2\delta\). We use the looser estimates
\[
   |a_i^0\times a_j^0|\le5\delta,\qquad
             |A_i^0 A_j^0-A_j^0 A_i^0|\le10\delta .                \tag{5}
\]
Thus the constant links \(A_i^0\) obey the same signed swap rule with cost \(10\delta\). They need not commute.

For \(z\in\mathbb Z^4\) take \(T(z)\) to be transport from zero to \(z\) using the full run in coordinate 1, then 2, 3 and 4, running backward for negative components. Define
\[
    B(z)=(A_1^0)^{z_1}\cdots(A_4^0)^{z_4},\qquad
                    Q(z)=B(z)^{-1}T(z).
\]
The links in \(T\) are the periodic lift. If \(|z_i|\le N_i\) for all \(i\), sorting a final extra step into this path costs at most \(8b\) swaps and then a possible cancellation. Apply this to \(T\) and also to \(B\). With \(x\) the residue of \(z\),
\[
            |Q(z)U_{x,i}- A_i^0 Q(z+e_i)|\le88 b\delta .          \tag{6}
\]
Indeed \(T(z)U_{x,i}\) is near \(T(z+e_i)\), and \(B(z) A_i^0\) is near \(B(z+e_i)\) with the respective swap costs.

There is also a uniform bound on the change of \(Q\) across a whole period. Use \(0\le x_i<N_i\) and \(n_i\in\{0,-1\}\). Write \(Nn=(N_1 n_1,\ldots,N_4 n_4)\). The path of the four full runs with exponents \(n_i\) followed by the path to \(x\) has transport
\[
                     H_1^{n_1}\cdots H_4^{n_4}\,T(x).
\]
This uses periodicity even for a negative run, which is the inverse of the positive loop. The same expression with \(B(x)\) in place of \(T(x)\) holds for the constant links since \((A_i^0)^{N_i}=H_i\). Sorting either word of length at most \(16b\) and canceling gives its ordered path to \(x+Nn\), with at most \(256b^2\) swaps. The whole-run factors cancel from the quotient. Hence
\[
                        |Q(x+Nn)-Q(x)|\le3000\rho .               \tag{7}
\]

Use the product tent on the cover and take a quaternion sum,
\[
       w(z)=\prod_j(1-|z_j|/N_j)_+,\qquad
       Y(x)=\sum_{n\in\mathbb Z^4}w(x+Nn)Q(x+Nn).
\]
The weights sum to one and the sum is periodic by reindexing. Also \(Y(0)=1\). For the representative \(x\) above, only \(n_i\in\{0,-1\}\) can occur in the weights of \(Y(x)\) or \(Y(x+e_i)\). In particular \(|Y(x)|\ge1-3000\rho\ge1/2\). Across that edge the sum of absolute changes of the weights is \(2/N_i\), by the one-dimensional tent and the product in the other coordinates. To estimate
\[
                      Y(x)U_{x,i}-A_i^0Y(x+e_i),
\]
first use the weights of \(Y(x+e_i)\) on both terms and apply (6). In the remaining difference the weight changes sum to zero. Subtract \(Q(x)U_{x,i}\) in every summand and apply (7). The result has norm at most
\[
                    88 b\delta+(2/N_i)3000\rho\le6088 b\delta .
\]
Normalize \(P_x=Y(x)/|Y(x)|\). Normalization commutes with unit quaternion multiplication and is \(4\)-Lipschitz on norms at least \(1/2\). A principal logarithm has norm at most \(\pi/2\) times the chord to one. These bounds give (1) with \(P_0=1\). The entire transverse-area cost in (7) is multiplied by the change of the tent, including at a wrapping link.

For a fixed face, its quaternion product \(F(\tau)\) on the path has endpoint chords at most \(10\delta\) and \(\delta\). Twice differentiating its four factors gives \(\sup_\tau |F''(\tau)|\le(4 C_0 b\delta)^2\), also for inverse links. Linear interpolation between endpoint products has error at most \(\sup|F''|/8\) by the scalar second derivative bound applied to every unit linear functional. Thus the face chord is at most \(10\delta+2 C_0^2\rho\delta\le12\delta\). Any straight coordinate loop has product within \(N_i C_0 b\delta\le2 C_0\rho\) of \((A_i^0)^{N_i}=H_i\), by telescoping. This proves the first assertion.

### 2. A uniform derivative on a mean-zero gauge tangent

For the rest of the proof start with the path just constructed. We do not pin the changing gauges during continuation. Write
\[
          \Psi(G,a,v)_{x,i}=G_x e^{v_{x,i}} e^{a_i}G_{x+i}^{-1},
       \qquad \sum_x v_{x,i}=0,\quad D^*v=0 .
\]
Use tangent variables \(\dot G_x=G_x\xi_x\) with \(\sum_x\xi_x=0\), \(\dot a=h\) and \(\dot v=w\) in the same linear subspace as \(v\). The link output is trivialized as \(Y_{x,i}=G_x^{-1}(\dot\Psi\Psi^{-1})_{x,i}G_x\). Put
\[
              L_z y=\int_0^1 {\rm Ad}(e^{s z})y\,ds .
\]
Differentiating the exponential gives this right-translated differential. Since conjugation rotates by angle \(2s|z|\) about the axis of \(z\), \(\|L_z\|\le1\), \(\|L_z-I\|\le |z|\). Direct multiplication at one link gives
\[
  Y_{x,i}=\xi_x+L_{v_{x,i}} w_{x,i}
       +{\rm Ad}(e^{v_{x,i}})L_{a_i}h_i
       -{\rm Ad}(e^{v_{x,i}}e^{a_i})\xi_{x+i}.                    \tag{8}
\]
We claim that whenever
\[
        \max_i N_i |a_i|\le0.55\pi,\qquad b\|v\|_\infty\le1/200,    \tag{9}
\]
the map is invertible between the indicated tangent spaces and
\[
           \|D\xi\|_2+\sqrt W\, |h|+\|w\|_2\le80\|Y\|_2.            \tag{10}
\]
Use \(|h|^2=\sum_i |h_i|^2\).

First take \(v=0\). At zero frequency only \(L_{a_i}h_i\) remains, with inverse norm at most \(3\) since \(|a_i|\le0.55\pi/3\). Use the normalized Fourier transform so Parseval holds with counting norms. At nonzero frequency \(k\), put
\[
    \theta_i=2\pi k_i/N_i,\qquad z_i=1-e^{{\rm i}\theta_i},
       \qquad B_i=I-e^{{\rm i}\theta_i}{\rm Ad}(e^{a_i}),
                   \qquad M=\sum_i \bar z_i B_i .
\]
In the complexified color space the Hermitian part of \(M\) is at least \((9/40)|z|^2 I\). Indeed for each \(i\) separately diagonalize its rotation. Its three eigenvalues are \(e^{2{\rm i}\sigma|a_i|}\), \(\sigma=0,1,-1\). If \(1\le k_i<N_i\), the corresponding real part in the summand is
\[
   4\sin(\pi k_i/N_i)
           \sin(\pi k_i/N_i+\sigma|a_i|)\cos(\sigma|a_i|).
\]
The shifted sine has argument at distance at least \(0.45\) times the original distance to the nearer endpoint of \([0,\pi]\), since \(|a_i|\le0.55\pi/N_i\). Monotonicity and concavity of sine on \([0,\pi/2]\) give a factor at least \(0.45\) relative to the unshifted sine. The cosine is at least \(1/2\). Zero components \(k_i\) contribute zero. This is the component estimate of YM-R162 (5). Each Hermitian lower bound holds in every basis, so no simultaneous diagonalization or collinearity is necessary.

Since \(\sum_i\bar z_i\widehat w_i=0\), solve first
\[
          \widehat\xi=M^{-1}\sum_i\bar z_i\widehat Y_i,
            \qquad \widehat w_i=\widehat Y_i-B_i\widehat\xi .
\]
We have \(|z||\widehat\xi|\le5|\widehat Y|\). Also \(|z|\ge2/b\) and the column operator with components \(B_i\) has norm at most \(|z|+4\max_i|a_i|\le5|z|\). Consequently \(|\widehat w|\le26|\widehat Y|\). The solution respects conjugate frequencies by uniqueness, hence gives the real inverse. The left side of (10) is bounded by \(40\|Y\|_2\) at \(v=0\).

Turning on \(v\) changes (8) in norm by at most
\[
   \|v\|_\infty\big(\|w\|_2+2\sqrt W |h|+4\|\xi\|_2\big)
          \le2b\|v\|_\infty
                 \big(\|D\xi\|_2+\sqrt W |h|+\|w\|_2\big).
\]
Here each vertex occurs four times as the head of a link and \(\|\xi\|_2\le(b/2)\|D\xi\|_2\). Composing with the previous inverse gives a perturbation of norm at most \(80/200\) in (9). The geometric series proves (10).

### 3. An ordinary lattice estimate at a chosen radius

For any mean-free link field with \(D^*v=0\) define
\[
       (dv)_{ij}=D_j v_i-D_i v_j,\qquad
             \Delta=\sum_j D_j^*D_j .
\]
Thus \((dv)_{ij}(x)=v_{x,i}+v_{x+i,j}-v_{x+j,i}-v_{x,j}\). The identity \(\sum_j D_j^*(dv)_{ij}=\Delta v_i\) uses only commutation of ordinary differences. Taking the inner product with \(v_i\) and summing gives \(\|\nabla v\|_2^2=\|dv\|_2^2\), counting \(i<j\) on the right. For any \(0<r\le b\),
\[
          \|v\|_\infty\le4r^{-2}\|v\|_2+6r\|dv\|_\infty .           \tag{11}
\]
Indeed
\[
       v_i=e^{-r^2\Delta}v_i
          +\sum_{j\ne i}\int_0^{r^2}
                      e^{-s\Delta}D_j^*(dv)_{ij}\,ds .
\]
The squared row norm of the first heat is the diagonal at time \(2r^2\). Its one-direction factor is
\[
       \frac1{N_j}\sum_{k=0}^{N_j-1}e^{-8r^2\sin^2(\pi k/N_j)}
              \le \frac1{N_j}+\frac{\sqrt\pi}{\sqrt{32}\,r}
              \le 2/r .
\]
Use \(\sin(\pi k/N_j)\ge 2\min(k,N_j-k)/N_j\) and bound the remaining Gaussian sum by an integral. Multiplying four factors and taking a square root gives \(4/r^2\).

For the integral, the kernel is a first difference of the walk law. The walk at time \(s\) has in each coordinate a difference of two independent Poisson counts of mean \(s\), reduced modulo its period, with independence across coordinates. This follows by expanding the exponential of the commuting forward and backward shifts minus twice the identity. Shifting the walk by one step is realized by adding one to a single count. The sum of absolute differences of that count's probabilities under the shift is
\(\mathbb E|1-K/s|\le s^{-1/2}\) for \(K\) Poisson of mean \(s\), by the ratio of consecutive masses and its variance \(s\). Convolution and passage to residues cannot increase this sum. Thus the kernel of \(e^{-s\Delta}D_j^*\) has row absolute sum at most \(s^{-1/2}\). Integrating and counting three directions proves (11).

### 4. Continuation in the transverse chart

Start at \((G,a,v)=(1,a^0,0)\). As long as (9) holds strictly, solve (8) for the tangents with output \(Y_{x,i}={\rm Ad}(G_x^{-1})u_{x,i}\) and use these tangents for the evolution in \(\tau\). This is a smooth finite-dimensional differential equation by (10). The gauge tangent condition is imposed separately at every time. There is no requirement that its distribution integrate to a fixed gauge section. The evolution preserves the linear constraints on \(v\), and \(\dot\Psi\Psi^{-1}=u\) gives \(\Psi=U(\tau)\).

The speed estimate \(\|Y\|_2=\|u\|_2\le2\sqrt W C_0 b\delta\) and (10), integrated for time at most one, give
\[
       \|v\|_2\le C_1 b\rho,\qquad
        \max_i |a_i-a_i^0|\le160 C_0\rho/b .                      \tag{12}
\]
In particular \(\max_i N_i |a_i|\le0.53\pi+320 C_0\rho<0.54\pi\). On (9), \(|a_i|,|a_i^0|\le2/b\). Expanding the difference of cross products in (5) with (12) gives
\[
                       |a_i\times a_j|\le C_2\delta .             \tag{13}
\]
The constant face built from \(e^{a_i}\) thus has chord at most \(2 C_2\delta\), by the imaginary-part formula.

Write \(V_*=\|v\|_\infty\). At the current \(a,v\) compare a face in \(\Psi\), after stripping the vertex gauges, with the same face at \(v=0\). Vary the four \(v\)'s by a common multiplier from zero to one. The derivative of the quaternion face product at zero differs from the oriented sum \((dv)_{ij}\) by at most \(32 V_*/b\). Indeed each of four inserted signed vectors has left and right constant factors of total chord cost at most \(4\max_i |a_i|\le8/b\) when replaced by ones. The inverse factor has the inserted negative vector on the other side of its constant, which gives the same bound. The second derivative has norm at most \(16 V_*^2\) by the four-factor product rule. The endpoint at multiplier one has chord at most \(12\delta\) by Section 1 and conjugation invariance. Hence
\[
 \|dv\|_\infty
      \le (12+2C_2)\delta+32 V_*/b+8 V_*^2
      \le C_3\delta+33 V_*/b                                     \tag{14}
\]
under (9). This argument uses the constant face separately. A bound by the square of the largest constant angle in place of (13) would give an error independent of the plaquette smallness.

No integrality or lower bound of one on the real smoothing radius is needed. Take \(r=b/512\) in (11), with (12) and (14). We obtain
\[
        V_*\le \left(4\cdot512^2 C_1+
                     \tfrac6{512}C_3\right)b\delta
                     +\tfrac{198}{512} V_* .
\]
The last coefficient is below \(1/2\). Thus \(V_*\le C_4 b\delta\), \(bV_*\le1/400\), and (14) gives \(\|dv\|_\infty\le C_5\delta\). Both strict conditions for continuation have a fixed margin. In particular if the supremum of times through which the solution satisfies (9) were below one, the same improved bounds would hold up to that supremum. At every finite \(b\) the gauge variables are compact and the other variables remain in a bounded closed subset of the smooth inverse region. The differential equation therefore continues to \(\tau=1\). Finally \((4W)^{1/4}\le3b\) and \(\sqrt{6W}\le10b^2\) yield the two summed estimates in (3).

### 5. Pinning, angles and sign scope

At \(\tau=1\) put \(R=G_0\). Returning from (1) to the signed original field, take \(g_x=P_x^{-1}G_x R^{-1}\) and conjugate \(a,v\) by \(R\). Then \(g_0=1\), and (2) holds for \(U^{(\rm signed)}\) as defined in the Result with these conjugated parameters. The final conjugating element \(R\) need not be close to one. The estimates of norms, angle lengths and cross products are unchanged. To see the direction estimate for the new \(a\), the product on the based loop is exactly \(H_i\) and is within \(N_i\|v\|_\infty\le2 C_4\rho\) of \(e^{N_i a_i}\). On the closed angle cap through \(0.55\pi\) the principal logarithm is \(2\)-Lipschitz in the chord. Indeed for unit axes \(n,n'\) and angles \(r,s\) on that cap,
\[
 \begin{aligned}
    |e^{rn}-e^{sn'}|^2
       &=4\sin^2((r-s)/2)+\sin r\,\sin s\,|n-n'|^2,\\
    |rn-sn'|^2&=(r-s)^2+rs|n-n'|^2 .
 \end{aligned}
\]
Use \(\sin r\ge r/2\) there and the same bound on \(|r-s|/2\). This proves the based estimate in (3).

Finally, if the largest \(|a_i|\) is at most \(\sqrt{C_2\delta}\), take any common axis and the closer sign for each length. Otherwise use the direction of a largest vector. By (13) each perpendicular component has norm at most \(\sqrt{C_2\delta}\). Keeping the length and taking the closer sign changes a vector by at most \(\sqrt2\) times that perpendicular component. This proves the collinear estimate, also when all four vectors vanish.

The chart is used here for coverage. No identification between distinct sign choices, or uniqueness within a larger parameter domain, enters the proof.

## Not done / not checked

GAP: No distributional bound on the maximum plaquette chord or comparison of the covered integral to the full partition has been used. The smallness condition is on every face. The result alone gives neither a thermal cost estimate nor a mass gap.

## Resume here

Use Section 1 for a path with uniformly controlled face chords if a different continuation argument is preferred. For direct coverage check (8) at noncommuting constants, the heat estimate (11), and the absorption in (14). The constants in (4) are deliberately conservative.
