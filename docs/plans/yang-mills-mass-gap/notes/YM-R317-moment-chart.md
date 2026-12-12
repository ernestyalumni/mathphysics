# YM-R317 | A plaquette moment for periodic chart coverage

## Result

Use the periodic \(SU(2)\) lattice of YM-R315 in four dimensions with integer sides \(b\le N_i\le2b\), \(b\ge3\), \(W=\prod_i N_i\). For links \(U\) write
\[
      f_p(U)=|U_p-1|,\qquad
      \rho=b^{7/4}\|f(U)\|_{16}.
                                                               \tag{1}
\]
All norms are unnormalized counting norms, using the quaternion chord, one orientation per elementary face and positive links. In terms of the Wilson price \(p_F=1-{\rm Re}\,U_F\) on a face \(F\),
\[
                  \rho^{16}=2^8 b^{28}\sum_F p_F^8 .
\]
Thus a moment of the face prices suffices in place of a simultaneous bound on every scaled price.

Suppose \(\rho\le c\) for a sufficiently small absolute \(c>0\). Choose any of the sixteen center sign patterns for which the straight handles \(H_i(0)\) based at zero have angles at most \(0.53\pi\). Such patterns exist since multiplying all wrapping links of a direction by \(-1\) flips just its handle and preserves every face. Use \(U\) for this signed field.

There are a periodic based gauge \(P_x\), constants \(A_i^0=e^{a_i^0}\) and imaginary quaternions \(u_{x,i}\) such that
\[
 \begin{aligned}
  P_x U_{x,i}P_{x+i}^{-1}&=e^{u_{x,i}} A_i^0,\qquad P_0=1,\\
  \|u\|_{16}&\le C b^{-3/4}\rho,\qquad \|u\|_2\le C b\rho,\\
  \max_i N_i|a_i^0|&\le0.535\pi,\qquad
               \max_{i,j}|a_i^0\times a_j^0|\le C\rho/b^2 .
 \end{aligned}                                                   \tag{2}
\]
For the entire path \(U(\tau)_{x,i}=e^{\tau u_{x,i}}A_i^0\), \(0\le\tau\le1\),
\[
 \begin{aligned}
   \|f(U(\tau))\|_8&\le C b^{-3/2}\rho,\qquad
                           \|f(U(\tau))\|_2\le C\rho,\\
   \big|{\rm angle}\,H_i(x,U(\tau))
                -{\rm angle}\,H_i(0,U)\big|&\le C\rho
                                \qquad\text{for every }x,i .
 \end{aligned}                                                   \tag{3}
\]
Here \(H_i(x,\cdot)\) is the positive straight coordinate loop based at \(x\), and the angle of a unit quaternion is its distance to one on the unit three-sphere. The constants in (2) are obtained from handles at a selected root. They need not be roots of the handles based at zero.

Sections 1–4 give (2)–(3) independently of any continuation. Section 5 proves the resulting coverage in the chart
\[
       U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad
       g_0=1,\quad \sum_x v_{x,i}=0,\quad D^*v=0 ,
                                                               \tag{4}
\]
where \(D_i h(x)=h(x)-h(x+i)\), \((dv)_{ij}=D_jv_i-D_iv_j\). In this chart
\[
 \begin{aligned}
  \max_i N_i|a_i|&\le0.54\pi,\qquad
      \max_i |N_i a_i-\log H_i(0,U)|\le C\rho,\\
  \max_{i,j}|a_i\times a_j|&\le C\rho/b^2,\qquad
            b\max_i|a_i-\widetilde a_i|\le C\sqrt\rho,\\
  b\|v\|_\infty+b^{-1}\|v\|_2+\|v\|_4
       +b^{3/2}\|dv\|_8+\|dv\|_2&\le C\rho .
 \end{aligned}                                                   \tag{5}
\]
The \(\widetilde a_i\) are collinear and have lengths \(|a_i|\). Throughout, \(C\) denotes absolute constants that may increase across estimates. The smallness threshold \(c\) can be decreased a finite number of times and has no logarithmic dependence on the sides.

## Labels

**conjectured**. Paper extension of the periodic construction and derivative argument of YM-R315 to a summed plaquette hypothesis. Uses the same sign convention and ordinary transverse slice as YM-R162. No measurements, formal replay or mass-gap claim.

## Evidence

### 1. A discrete oscillation estimate

For a rectangular lattice box \(B\) in dimension \(d\), with all side counts comparable to \(b\), and \(p>d\), we use
\[
            {\rm osc}_B h\le C b^{1-d/p}\|\nabla h\|_{\ell^p(B)}.
                                                               \tag{6}
\]
The gradient lists just nearest-neighbor differences inside the box. The estimate therefore also holds on a torus, by restricting to a fundamental box. Constants in this step can depend on the side ratios, \(d,p\), all bounded and fixed in the uses below.

To prove it, intersect \(B\) with the closed coordinate cube of radius \(r\) about a lattice site of \(B\). Let \(r\) run from 1 through successive powers of two until the whole box is reached. Each intersection \(Q\) has all side counts comparable to \(r\), also at corners. Join each ordered pair of sites of \(Q\) by its ordered coordinate path. A given edge is used by at most \(C r^{d+1}\) pairs since \(d-1\) of the endpoint coordinates are specified. The mean pairwise absolute difference is thus bounded by
\[
       C r^{1-d}\sum_{e\ {\rm inside}\ Q}|\nabla_e h|
                 \le C r^{1-d/p}\|\nabla h\|_{\ell^p(Q)}.
\]
This bounds successive mean differences up to a constant by the bounded ratios of consecutive cardinalities, also starting with the single site. Sum to the full-box mean. The positive exponent makes the sum geometric, proving (6).

For an arbitrary field let \(h_i\) be the angle of the \(i\)-loop as a function of the three transverse coordinates. Cyclically changing the starting point conjugates the loop, so the angle is well-defined. Comparing two adjacent parallel loops, connect the basepoints by the transverse link and use the \(N_i\) intervening faces. Moving that connecting step through the straight run one step at a time bounds the chord between one loop and the conjugate of the other by the sum of the intervening chords. The angle difference is at most \(\pi/2\) times that chord by the spherical triangle inequality. Hölder on the strip, followed by summation over strips, gives
\[
     \|\nabla h_i\|_8\le C b^{7/8}\|f\|_8,\qquad
                 {\rm osc}\,h_i\le C b^{3/2}\|f\|_8               \tag{7}
\]
by (6) in three dimensions. Each face containing direction \(i\) belongs to one strip in this count. On the original signed field \(\|f\|_8\le (6W)^{1/16}\|f\|_{16}\le C b^{-3/2}\rho\), so all parallel handle angles are at most \(0.53\pi+C\rho\le0.535\pi\) for small \(c\).

### 2. Select a root by translation, before normalizing a frame

For a trial root \(y\), lift the lattice periodically, measuring cover coordinates \(z\) from \(y\). Let \(T_y(z)\) be the transport along the ordered runs from \(y\) to \(y+z\), with negative steps allowed. On
\[
                       E=\prod_i[-N_i,N_i]\cap\mathbb Z^4
\]
consider the errors
\[
      e_{y,i}(z)=|T_y(z) U_{y+z,i}-T_y(z+e_i)| ,
        \qquad
      q_{y,ij}=|H_i(y)H_j(y)-H_j(y)H_i(y)| .
\]
Here \(e_i\) in the argument denotes the unit vector. Count edge errors only when both endpoints are in \(E\), a convention also used in (8) and (9). A fixed neighboring swap of two distinct coordinate directions costs the chord of the corresponding translated face, including for negative steps since inversion and conjugation preserve the chord. Opposite adjacent steps cancel. Sorting the final step of \(e_{y,i}(z)\) uses at most \(8b\) swaps. Exchanging full handle runs uses at most \(4b^2\) swaps. Each sorting sequence can be fixed independently of \(y\). Every chord used in a given swap has sixteenth norm over **uniform** \(y\) at most
\[
                  W^{-1/16}\|f\|_{16}\le b^{-2}\rho .
\]
No independence between swaps is required. Minkowski gives normalized sixteenth norms over \(y\) at most \(8\rho/b\) for each edge error and \(4\rho\) for each handle error.

Because \(|E|\le81W\), averaging the sum of the two nonnegative quantities
\[
     b^{12}\sum_{z\in E,i} e_{y,i}(z)^{16},
                        \qquad \sum_{i<j} q_{y,ij}^{16}
\]
bounds their sum at some root by \(C\rho^{16}\). Fix this root and suppress \(y\) on \(T\). Thus
\[
            \|e_y\|_{\ell^{16}(E)}\le C b^{-3/4}\rho,\qquad
                           \max q_{y,ij}\le C\rho .                \tag{8}
\]
This is a deterministic choice, without translating the observed based handles in the hypothesis.

Take \(a_i^*=N_i^{-1}\log H_i(y,U)\), \(A_i^*=e^{a_i^*}\), using the cap from (7). The quaternion identity \(|pq-qp|=2|{\rm Im}\,p\times{\rm Im}\,q|\) and the lower bound for \(\sin r/r\) on the cap give
\[
      |a_i^*\times a_j^*|+|A_i^* A_j^*-A_j^* A_i^*|
                                         \le C\rho/b^2.
\]
Define
\[
        B(z)=(A_1^*)^{z_1}\cdots(A_4^*)^{z_4},\qquad
                       Q(z)=B(z)^{-1}T(z).
\]
Sorting a last step among these constant links costs at most \(C\rho/b\). Consequently
\[
  E_i(z)=|Q(z)U_{y+z,i}-A_i^* Q(z+e_i)|,\qquad
             \|E_i\|_{\ell^{16}(E)}\le C b^{-3/4}\rho              \tag{9}
\]
for each \(i\), by (8) and \(|E|\le C b^4\).

### 3. All periodic discrepancies from the lifted edge errors

For \(n_i\in\{0,-1\}\) write \(Nn=(N_1n_1,\ldots,N_4n_4)\). On the closed box \(0\le z_i\le N_i\) consider the scalar
\[
                         r_n(z)=|Q(z+Nn)-Q(z)|.
\]
We have \(r_n(0)=0\) exactly. The ordered whole runs at \(Nn\) have transport \(\prod_i H_i(y,U)^{n_i}\) in the specified order, identical for \(B\) and \(T\). Negative whole runs are inverses by periodicity. The scalar difference on an edge satisfies
\[
               |r_n(z+e_i)-r_n(z)|\le E_i(z+Nn)+E_i(z).
\]
Indeed both start values of \(Q\) are multiplied on the right by the same physical link, and both end values on the left by the same \(A_i^*\). These are isometries. Both lifted arguments belong to \(E\). It follows from (6) in dimension four and (9) that
\[
                       \max_{n,z} r_n(z)\le C\rho .                \tag{10}
\]
The positive exponent \(1-4/16=3/4\) in (6) cancels the power in (9). This is the point where controlling only a typical discrepancy across a period would not suffice.

As in YM-R315 average with the product tent
\[
      w(z)=\prod_j (1-|z_j|/N_j)_+,\qquad
                Y(z)=\sum_{n\in\mathbb Z^4} w(z+Nn)Q(z+Nn).
\]
It is periodic and \(Y(0)=1\). On the closed box the weights sum to one, and only the shifts of (10) can occur. Thus \(|Y(z)|\ge1-C\rho\ge1/2\). For \(0\le z_j<N_j\), insert the weights at \(z+e_i\) on both sides of the edge comparison. The remaining differences of weights sum to zero and have absolute sum \(2/N_i\). Subtract \(Q(z)U_{y+z,i}\) from each summand of that remainder. By (10) this gives
\[
 |Y(z)U_{y+z,i}-A_i^*Y(z+e_i)|
    \le \sum_{n\in\{0,-1\}^4} E_i(z+Nn)+C\rho/b .
\]
All arguments are again in \(E\). Consequently its counting sixteenth norm on the fundamental box is bounded by \(C b^{-3/4}\rho\).

Normalize \(P'_{y+z}=Y(z)/|Y(z)|\), which costs at most a factor four by \(|p/|p|-q/|q||\le2|p-q|/\min(|p|,|q|)\) and the norm lower bound. Put \(R=(P'_0)^{-1}\), \(P_x=R P'_x\), \(A_i^0=R A_i^* R^{-1}\) and \(a_i^0={\rm Ad}(R)a_i^*\). The link differences from \(A_i^0\) have the same bound after conjugation. In particular the largest is at most \(C b^{-3/4}\rho\), so the principal logarithms defining \(u\) in (2) are unambiguous, costing at most the factor \(\pi/2\) relative to the chords. Finally
\(\|u\|_2\le(4W)^{7/16}\|u\|_{16}\le C b\rho\).
This proves (2).

### 4. Face and handle bounds along the whole path

On a face \(F\) the second derivative of the path product has norm at most \((\sum_{e\in\partial F}|u_e|)^2\) by differentiating its four factors, also for inverses. The initial face chord is at most \(C\rho/b^2\) by the cross product in (2), and the final chord is \(f_F(U)\). By comparison with linear interpolation between the endpoint quaternions,
\[
      f_F(U(\tau))\le C\rho/b^2+f_F(U)
                         +\tfrac18\left(\sum_{e\in\partial F}|u_e|\right)^2.
\]
Use \(\|f(U)\|_8\le C b^{-3/2}\rho\), \(\|u\|_{16}^2\le C b^{-3/2}\rho^2\) and bounded face incidence to get the eighth norm estimate in (3). Hölder gives the second norm bound. No pointwise bound of order \(\rho/b^2\) on each face has been used.

For a fixed direction \(i\), the mean over parallel lines of the chord from the current product to \((A_i^0)^{N_i}\) is at most
\[
            \frac{N_i}{W}\sum_x |u_{x,i}|
                    \le N_i W^{-1/16}\|u\|_{16}\le C\rho .
\]
Choose the same fixed starting coordinate in direction \(i\) for every product. The chord estimate follows by telescoping and holds uniformly over \(\tau\) even when the supremum is taken on each line separately. It bounds the mean absolute angle difference as well, up to the factor \(\pi/2\). At each \(\tau\), (7) and the eighth norm estimate also bound the oscillation of those angles by \(C\rho\). The reference angle \(N_i|a_i^0|\) equals that of \(H_i(y,U)\), within \(C\rho\) of the original angle at zero by (7). This proves the all-line assertion (3).

### 5. Direct continuation and an eighth-norm heat estimate

This section is a separate consequence of (2)–(3). Use the transverse chart without a pin during the path,
\[
            \Psi(G,a,v)_{x,i}=G_x e^{v_{x,i}}e^{a_i}G_{x+i}^{-1}.
\]
The derivative estimate YM-R315 (8)–(10) applies whenever
\[
                 b\|v\|_\infty<1/200,\qquad
                           \max_i N_i|a_i|<0.55\pi .               \tag{11}
\]
It uses \(\dot G_x=G_x\xi_x\) with \(\sum_x\xi_x=0\) and \(\dot v\) in the mean-free, divergence-free subspace. In those variables the derivative is invertible with
\[
       \|D\xi\|_2+\sqrt W|\dot a|+\|\dot v\|_2\le80\|\dot\Psi\|_2 .
\]
The metric of the output is the ordinary unit quaternion tangent metric. This derivative bound holds at noncommuting constants. It is the only chart inverse estimate needed here.

Start at \((1,a^0,0)\). Invert the derivative on the velocity \(\dot\Psi_{x,i}\Psi_{x,i}^{-1}=u_{x,i}\) to define a smooth differential equation while (11) holds. Then \(\Psi=U(\tau)\) and the speed has norm \(\|u\|_2\). Work up to time one on the maximal interval on which (11) holds. Integrating there yields
\[
                \|v\|_2\le C b\rho,\qquad
                         \max_i |a_i-a_i^0|\le C\rho/b .          \tag{12}
\]
In particular \(\max_i N_i|a_i|\le0.54\pi\) for small \(c\), and \(|a_i\times a_j|\le C\rho/b^2\). The chord for a face formed from the constants alone is at most \(C\rho/b^2\).

To estimate the ordinary curl, strip off the vertex gauges on each face and vary all four \(v\)'s from zero by a common scalar multiplier. The first derivative at zero differs from the oriented sum of those \(v\)'s by at most \(C b^{-1}\sum_{e\in\partial F}|v_e|\), since each left or right constant factor can be replaced by one at cost \(O(b^{-1})\). The second derivative everywhere is bounded by \((\sum_{e\in\partial F}|v_e|)^2\). By (11) the quadratic remainder is bounded by \(C b^{-1}\sum_{e\in\partial F}|v_e|\). Using the current face estimate (3) and the constant face chords then gives
\[
               \|dv\|_8\le C b^{-3/2}\rho+C b^{-1}\|v\|_8 .
                                                               \tag{13}
\]

We need an ordinary lattice estimate with no logarithmic loss. For a mean-free, divergence-free \(v\) and \(0<r\le b\),
\[
          \|v\|_\infty\le4r^{-2}\|v\|_2+C\sqrt r\,\|dv\|_8 .        \tag{14}
\]
Put \(\Delta=\sum_j D_j^*D_j\). Then \(\Delta v_i=\sum_{j\ne i}D_j^*(dv)_{ij}\), and
\[
      v_i=e^{-r^2\Delta}v_i+
           \sum_{j\ne i}\int_0^{r^2}e^{-s\Delta}D_j^*(dv)_{ij}\,ds .
\]
The squared row norm of \(e^{-r^2\Delta}\) is its diagonal at twice the time. Each of the four directional factors is at most \(1/N_j+\sqrt{\pi}/(\sqrt{32}\,r)\le2/r\) by the elementary Fourier sum in YM-R315 Section 3. This gives the first term in (14). For \(0<s\le b^2\), the ordinary heat kernel \(k_{s/2}\) has \(\|k_{s/2}\|_1=1\) and \(\|k_{s/2}\|_\infty\le C s^{-2}\) by the same Fourier sum. Its one-step difference has first norm at most \(\sqrt{2/s}\). Indeed the walk at time \(s/2\) is the difference of independent Poisson counts of mean \(s/2\) in each coordinate, taken modulo the periods. Shifting one such count by one has absolute mass difference \(\mathbb E|1-2K/s|\le\sqrt{2/s}\) with \(K\) of mean and variance \(s/2\). Passing to the walk and residues contracts this difference. Convolving the differentiated half-time kernel with the other half then gives
\[
    \|D_j^* k_s\|_{8/7}
       \le\|D_j^* k_{s/2}\|_1\,\|k_{s/2}\|_{8/7}
       \le C s^{-1/2}s^{-1/4}=C s^{-3/4}.
\]
Hölder and integration up to \(r^2\) prove (14).

Take \(r=b\) in (14). Combine (12)–(13) with
\(\|v\|_8\le\|v\|_2^{1/4}\|v\|_\infty^{3/4}\).
For \(X=b\|v\|_\infty\) the result is
\[
                          X\le C\rho+C\rho^{1/4}X^{3/4} .
\]
Either \(X\le2C\rho\) or division by \(X^{3/4}\) gives \(X\le(2C)^4\rho\). Thus \(X\le C'\rho\), which for small \(c\) gives a fixed margin in the other inequality of (11). Compactness of the gauges and the bounded parameters inside the smooth inverse region permit continuation to one. Equation (13) now gives \(\|dv\|_8\le C b^{-3/2}\rho\). The fourth norm of \(v\) and the second norm of \(dv\) follow by counting cells. As usual \(\|\nabla v\|_2=\|dv\|_2\) by the ordinary difference identity and \(D^*v=0\).

At time one set \(R=G_0\), \(g_x=P_x^{-1}G_x R^{-1}\) and conjugate \(a,v\) by \(R\) to obtain (4). The based handle \(H_i(0,U)\) differs from \(e^{N_i a_i}\) by a chord at most \(N_i\|v\|_\infty\le C\rho\) after this conjugation. The principal logarithm is uniformly Lipschitz on the cap through \(0.55\pi\), as checked in YM-R315 Section 5, giving the based bound in (5). Finally, among \(b a_i\) choose the axis of a largest vector if its length is larger than \(\sqrt{C\rho}\), where \(C\rho\) bounds all their cross products. Every perpendicular component is then at most \(\sqrt{C\rho}\). For smaller maximum length any axis suffices. Keep each length and take the closer sign on the chosen axis. This changes each \(b a_i\) by at most \(\sqrt{2C\rho}\), completing (5).

## Not done / not checked

GAP: This is deterministic coverage under (1). Bounds on the moment under the Wilson probability, chart injectivity, Jacobians and the action integral are separate questions. In particular the estimate does not apply at physical scaling without additional input, and no mass gap follows.

## Resume here

For the path alone check (8) by averaging over root translations, then the exact starting values and covariant cancellation in (10). For the direct continuation check the power \(s^{-3/4}\) and the interpolation after (14). The small quantity is the single counting moment (1).
