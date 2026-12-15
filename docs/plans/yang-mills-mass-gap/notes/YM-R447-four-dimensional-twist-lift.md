# YM-R447. Four-dimensional twist-resolved lifting from smaller Wilson boxes

## Result

For periodic fundamental \(SU(2)\) Wilson action, positive transfer and all 64 combinations of the six \(\mathbb Z_2\) twist bits on boxes with sides in \(\{n,2n\}\) give a finite arithmetic procedure for bounding the **ordinary** cube defect
\[
              \Delta(2n)=16\log Z((2n)^4)-\log Z((4n)^4).
\]
The procedure can also bound the ordinary last-leg purity defect on \(2n\times(4n)^3\). It uses no direct contraction at a side \(4n\), a feature also available from the ordinary-only lift. The resolved comparison succeeds only while a stated normalized block-purity recurrence remains in its domain and produces a sufficiently small ordinary bound. The inputs retain electric charges and signed magnetic Fourier coefficients. Averaging twists alone cannot substitute for the return to the ordinary trace.

This extends the flux-free construction of Francescato, Hexagon 2612.00919v1, Theorem 2.1 and Section 6.1, from one magnetic bit to three in a time cut. In four dimensions some Fourier modes can miss the doubled axis. Their propagation needs a different formula because the charge squaring step for a touched mode cannot be applied to them.

## Labels

**Conjectured** under the program's review convention. The exact arithmetic procedure is conditional on the positive Wilson transfer and proposed cochain and block arguments here. No spin-foam or numerical seed result is claimed in this note.

## Evidence

### 1. Twist representation and ordinary comparison

Index twists by \(z\in V=(\mathbb Z_2)^{\binom42}\), the coordinate pairs. Represent the twist for pair \(\mu,\nu\) by flipping the plaquette argument on the stack with base coordinates \(x_\mu=n_\mu-1,\ x_\nu=n_\nu-1\), over all other coordinates. These independent stacks are closed two-cochains. The sign of an incidence is immaterial over \(\mathbb F_2\). A time direction i splits \(V=E_i\oplus M_i\), with E the three coordinate pairs containing i and M the three other pairs. Put \(q=|M_i|=8\). For each magnetic \(m\in M_i\) alter the spatial Wilson factors by the corresponding stacks on every slice. Multiplication by their positive square root conjugates the usual projected positive electric convolution. The resulting \(T_m\) is positive trace class. Spatial center cuts are commuting involutions, commute with \(T_m\), and preserve site gauge projection, since a cut flips an even number of links in every affected spatial plaquette.

For time length t, the electric stacks act by applying the corresponding three center cuts on the final temporal crossing. A single cut changes exactly the temporal plaquettes in its specified stack after site gauge averaging. Different cuts commute. The trace formula is therefore
\[
       Z[z]=\sum_{e\in E_i}(-1)^{e\cdot z_E}Y_m(e;t),
       \qquad
       Y_m(e;t)=\operatorname{Tr}(P_e T_m^t)\ge0,\qquad m=z_M .
\]
Here \(P_e\) is the finite character projector for the three cuts. The change holds also for \(t=1\) by the cyclic trace formula for the continuous trace-class kernel. It does not require a positivity conclusion for each full six-bit Fourier coefficient.

Define
\[
 \bar Z=\frac1{|V|}\sum_{z} Z[z],\qquad
 r_f=\frac{\sum_z(-1)^{f\cdot z} Z[z]}{\sum_z Z[z]}.
\]
Then
\[
       \bar Z=\frac1q\sum_m Y_m(0;t),\qquad
       r_f=\frac1{q\bar Z}\sum_m(-1)^{f_M\cdot m}Y_m(f_E;t).
                                                               \tag{1}
\]
In particular \(r_0=1\), \(|r_f|\le1\), and truncating f to its E part yields \(r_{f_E}\ge |r_f|\). Positivity of each \(Z[z]\) follows directly from the signed plaquette arguments in a real positive Boltzmann density. Along any time axis one may drop the electric cuts, obtaining \(Z[z]\le Z[z_M]\) by the spectral trace inequality. Choosing axes successively incident to nonzero twist pairs reduces the support to zero. Hence every twisted trace is at most the ordinary untwisted \(Z=Z[0]\). Write
\[
 R=Z/\bar Z-1=\sum_{f\ne0}r_f\ge0 .
\]
The absolute signs of magnetic Fourier coefficients still matter in estimating the imbalance.

### 2. A longitudinal purity update and all Fourier modes

Write \(\bar d_i(x)=2\log\bar Z(x)-\log\bar Z(D_i x)\), with \(D_i\) doubling side i. Normalize the neutral magnetic block traces at x as \(A_m=Y_m(0;t)/\bar Z(x)\), with mean one over m. Put \(P_m=Y_m(0;2t)/Y_m(0;t)^2\), \(E=e^{-\bar d_i}\), and
\[
       J_i^2 =q^{-1}\sum_m(A_m-1)^2
                   =\sum_{f\in M_i\setminus\{0\}}r_f^2,\qquad
       \eta_i=1+J_i^2-E
                   =q^{-1}\sum_m A_m^2(1-P_m)\ge0 .           \tag{2}
\]
In particular \(E\le1+J_i^2\). To bound the next purity in the same direction, let \(A'_m=A_m^2P_m/E\) and \(P'_m\) be the inside-block purity after the first doubling. The elementary positive trace inequality \(1-P'_m\le(1-P_m)^2/(2P_m^2)\) follows by expanding the off-diagonal pair sums of the squared normalized eigenweights. Since \(q^{-1}\sum_m (A'_m)^2\ge1\),
\[
 e^{-\bar d_i(D_i x)}=\frac1q\sum_m (A'_m)^2P'_m
 \ \ge\ 1-\frac{q}{2E^2}\eta_i^2 .                             \tag{3}
\]
Here we used \(\sum A_m^4(1-P_m)^2\le(\sum A_m^2(1-P_m))^2\). A useful bound requires the right side of (3) to be positive.

At the same doubling \(x\to D_i x\) any Fourier mode with \(f_E\ne0\) satisfies
\[
               |r_f(D_i x)|\le q\,r_{f_E}(x)^2/E .             \tag{4}
\]
Use (1), square the charged trace in each magnetic block, and bound the sum of squares by the square of the sum. For \(f\in M_i\) one must instead use
\[
 r_f(D_i x)=E^{-1}\left(\sum_{h\in M_i}r_h(x) r_{f+h}(x)
                    -q^{-1}\sum_m (-1)^{f\cdot m}A_m^2(1-P_m)\right).
                                                                  \tag{5}
\]
This is the Fourier transform of the updated block weights, and the last term is bounded in absolute value by \(\eta_i\). With a fixed time axis in three dimensions, each of the other two axes is incident to the unique spatial magnetic pair. In four dimensions there are three spatial magnetic pairs, so a transverse doubling can miss one of them. Along any doubled axis an untouched pair requires (5). In a toy two-block rank-one example with unequal block traces and no internal excitations, the untouched normalized sign has a nonzero term linear in its old value; a quadratic replacement of (5) is thus generally false.

### 3. Rational recursion using only the basic boxes

The input consists of all twisted partitions on boxes with logarithmic side vector \(\ell\in\{0,1\}^4\), physical side lengths \(2^{\ell_i}n\), with fixed bare action. Symmetric boxes can be identified only by permutations preserving the action. Initialize \(U_f(\ell)\ge |r_f(\ell)|\) with \(U_0=1\), and \(L_i(\ell)\le e^{-\bar d_i(\ell)}\) at \(\ell_i=0\) by the corresponding averaged partition ratios. Normalize all partition data by any common per-plaquette factor; it cancels in these inputs. A positive lower bound L is needed at every used step.

If \(L=L_i(x)>0\) and \(J^2\le J_+^2=\sum_{h\in M_i\setminus0}U_h(x)^2\), use the following monotone versions of (2)–(5):
\[
\begin{aligned}
 G_i(x)&=1-\tfrac q2\max\{(1+J_+^2)/L-1,0\}^2,\\
 |r_f(D_i x)|&\le\min\{1,q\,U_{f_E}(x)^2/L\},
                             && f_E\ne0,\\
 |r_f(D_i x)|&\le\min\{1,[\sum_{h\in M_i}U_h(x)U_{f+h}(x)
                               +1+J_+^2-L]/L\},
                             &&f\in M_i\setminus0.
\end{aligned}                                                     \tag{6}
\]
Choose the displayed upper endpoint for \(|r_f(D_i x)|\), or use a tighter independently justified endpoint. \(G_i(x)\) is a lower endpoint for the purity in (3).

For different axes i,j the commuting-doubling identity holds for the single function \(\log\bar Z\). Its multiplicative version gives
\[
 e^{-\bar d_i(D_j x)}
   \ge \frac{L_i(x)^2 L_j(D_i x)}
                    {(1+J_{j,+}^2(x))^2}.                       \tag{7}
\]
Here the denominator uses \(e^{-\bar d_j(x)}\le1+J_j^2(x)\); no sign assumption on \(\bar d_j(x)\) is needed.

Induct on the sum of exponents in \(\ell\in\{0,1,2\}^4\). On a basic box all modes and all \(L_i\) for \(\ell_i=0\) are inputs. For \(\ell_i=1\) on a basic box use (3) on the corresponding parent with exponent i reduced to zero. For a nonbasic box choose a parent \(x\) by reducing one exponent \(\ell_j=2\) to one, and use (6) to obtain all mode bounds at the new box, taking a tighter bound if more than one parent is usable. To compute its \(L_i\) with \(\ell_i\le1\), use j distinct from i and (7). Its apparent same-level input \(L_j(D_i x)\) has j exponent one. Use (3) on the box \(D_j^{-1}D_i x\), whose total exponent is strictly lower, so this calculation does not form a cycle. If a required lower bound is nonpositive the procedure does not certify that continuation. The bound for \(L_i\) itself can also use (3) when \(\ell_i=1\). Keep the strongest valid lower endpoint.

When only the ordinary trace and the twist average are available on a basic box, the preceding transfer proof still gives each \(Z[0]-Z[z]\ge0\). The constant part cancels in a nontrivial Fourier mode, so \( |r_f| \le [\sum_z(Z[0]-Z[z])]/\sum_z Z[z]=R\). One may initialize all nonzero mode bounds by \(\min(1,R)\). This uses fewer input observables and can give a looser continuation. It still requires a small ordinary return on the starting cube.

At \(x_*=(2n)^4\), obtain purity bounds along a successive four-direction doubling path. If \(L_k\) is the bound at its k-th edge, \(k=0,\ldots,3\), telescoping gives
\[
 e^{-\Delta(2n)}
       \ge \frac{\prod_{k=0}^3 L_k^{\,2^{3-k}}}{(1+R(x_*))^{16}} . \tag{8}
\]
This uses \(Z((4n)^4)\ge\bar Z((4n)^4)\) and the exact ordinary return \(R(x_*)\) from the input. For one directional ordinary defect on a lifted box \(y\), independently use \(e^{-d_i(y)}\ge L_i(y)/(1+\sum_{f\ne0}U_f(y))^2\). Both bounds propagate rational certified inputs and require no logarithm until conversion to the chosen defect threshold.

## Not done / not checked

The ordinary-only recurrence also starts with the basic boxes by setting \(q=1,J=0,R=0\) and using the ordinary positive transfer on each cut. Compare the two procedures on the same volumes before attributing a gain to twist resolution. The magnetic imbalance and return can make the twisted certificate weaker, while sector resolution supplies additional input. The independent source audit is recorded in YM-R447r.

GAP: Those inputs, especially the ordinary return and neutral spectral weight, are unproved on the physical weak-coupling trajectory. Before relying on the reduction, check the six-plane canonical twists and the dynamic arithmetic in a solvable finite gauge model, then ask whether the domain and tolerance are met at an actual Wilson scale. No use of rank-one assumptions on the neutral block is licensed.
