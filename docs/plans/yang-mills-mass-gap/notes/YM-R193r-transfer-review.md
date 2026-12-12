# YM-R193r | Review of transfer decay and stationary block multiplicities

## Result

The Kimi reading of YM-R193 and the Kimi and Opus readings of YM-R197 support the finite-volume calculations. YM-R193 (2) holds with a Poincaré coefficient for that period. Equation (3) uses a common coefficient along an unbounded sequence of periods at fixed coupling and spatial size. Its conclusion applies to each positive excited transfer eigenvalue. YM-R197 (1) and (10) bound a sum over all those eigenvalues directly from the stationary law. Its physical application needs additional control of multiplicities. The massive scalar example in YM-R204 separates that requirement from both a Poincaré estimate and a small transfer cost.

## Labels

**conjectured**. Paper review. We use the compact smooth weighted heat and spectral theory specified in the two notes. The fixed-coupling applications retain their dependencies on YM-R190, YM-R192 and YM-R196. The scalar comparison is a check on the strength of the proposed hypotheses. The readings used c3ee9839 and c1ee5840. The checks here include the clarifications at 84561795 and 321bf87d. No formal replay or measurements.

## Evidence

### 1. Propagation, visibility and the stationary limit

In YM-R193 (4) the product connection preserves each link summand. The symmetric part of the similarity changes the mixed Hessian blocks by a factor \(\cosh(\log W_e-\log W_f)-1\). For \(c_a=\cosh(ak)-1\) the spatial diagonal block of the change costs at most \(2tc_1\), the temporal one costs zero, and the rectangular block costs at most \(t\sqrt{4\cdot12}\,c_{1/2}\). Count both incidences at time period two. The larger eigenvalue of the comparison matrix is at most \(3tc_1\) since \(4c_{1/2}\le c_1\).

Kimi's distinction between the two heat estimates matters. The full weighted argument uses \(\mathcal A\ge0\). Multiplication by \(W\) need not preserve exact forms. In a scalar orthonormal eigenbasis with positive eigenvalues \(\nu_i\) and coefficients \(G_i\),
\[
 \|e^{-s\mathcal A}dG\|^2
    =\sum_i\nu_i e^{-2s\nu_i}|G_i|^2
    \le e^{-2s/C}\|dG\|^2 .
\]
This scalar estimate applies to the unweighted exact data. Using \(3tc_1=C^{-1}\) throughout the weighted estimate gives the crossing time \(Ckd/2\) and the prefactor \(2C\) in (2).

The positive kernel \(D\) commutes with the gauge projection and has invariant ground function. For each positive excited projected eigenvalue, \(f=\psi_j/\psi_0\) is smooth and bounded at fixed spatial size. In (6) the diagonal terms after mean subtraction form a variance and \(f_{0j}=1\). The two ground-to-excited terms at separation \(H/2\) give at least \(2r_j^{H/2}/S_H\). This explains why the derivative prefactor can depend on \(j\) and spatial size when extracting the decay rate.

For fixed \(J\) the squared Hilbert–Schmidt error of the omitted kernel after division by \(\lambda_0^{H-J}\) is \(\sum_{j\ge1}r_j^{2(H-J)}\to0\) by trace summability. The fixed block factors are bounded, the reference measures are probabilities and \(S_H\to1\). Thus the densities converge in \(L^1\), allowing variances and squared gradients of fixed smooth tests to pass to (7). The order is \(H\to\infty\) at each fixed \(J\), followed by \(J\to\infty\). The direct construction of YM-R197 (2) already starts from the normalized block law. Opus correctly restricts the need for a periodic passage there to the use of periodic estimates as inputs.

### 2. The Gaussian identities and the single-mode bound

After \(Y'=h\cdot Y\), \(h\) is independent Haar and the conditional density of \(X\) against Haar is
\[
 \frac{\psi_0(x)D(x,y')}{\lambda_0\psi_0(y')} .
\]
On the invariant eigenfunctions \(D\psi_j=T\psi_j\), so the conditional mean of \(f(X)\) is \(r f(Y')\). In the observation \(Z=AX+BY'+G\), \(AB=t\) cancels the crossing interaction. At the negative end \(A(Z-BY')=A^2X+AG\to0\). At the positive end the normalized quaternion blocks of \(Z/A\) recover \(X\) in the bounded test. Conditional independence makes the covariance of \(f(X)\) with \(BY'\) given \(Z\) vanish. It follows from the two continuity equations that \(u'=2\mathbb E|\nabla w|^2\), with endpoints \(r^2,1\).

For lag \(k\ge1\) the forward and backward correlations of the averaged crossing with \(f\) are \(r^k\) and \(u r^k\). Their sum with the zero lag, divided by the variance factor as in Cauchy–Schwarz, gives the lower bound \((u+r)^2/(1-r^2)\) on the limiting variance per crossing in the sense of a lower limit. Overlap of successive spatial layers costs \((A+B)^2\). At a site there are six incident spatial links, each counted at two ends. Simultaneous invariance after averaging the noise permits taking the smaller temporal cost \(12\min(A^2,B^2)\). These tests are gauge invariant.

With \(L(s)\) as in YM-R193 (11),
\[
 I=\int_{\mathbb R}\frac{ds}{L(s)}
   =\int_1^\infty\frac{dx}{(x+1)^2+12}=\frac{\pi}{6\sqrt3},
 \qquad
 \frac{2I}{Ct}\le (1-r^2)\int_{r^2}^1\frac{du}{(u+r)^2}
   =2(\cosh\kappa_j-1).
\]
The large-\(tC\) asymptotic in the Kimi calculation belongs to this lower bound. An asymptotic equality for \(\kappa_j\) does not follow. The trial estimates in Section 4 of YM-R193 leave an extensive logarithm even with \(\delta=(1+t)^{-1/2}\). At \(t=7/20\) the pair \((823/8000,3/8)\) gives \(C<1000\) in (12). The empty-prefix estimate in YM-R196 (8) separately gives \(C<27\) under its fixed-coupling inputs.

### 3. Two tests for prefixes of the spectrum

For every finite mode set the polarized derivative in YM-R197 (5) is a positive semidefinite Gram matrix times two, so \(U(s)\succeq{\rm diag}(r_j^2)>0\). For the low-energy test, \(\sum_k c_{j,k}r_j^k=1\) and \(\sum_k c_{j,k}^2=1/\sum_{u=1}^{\ell}r_j^{2u}\). Conditional expectation onto the last slice recovers an orthonormal family. The Gram matrix \(R\) before conditioning therefore dominates the identity even with different coefficients for each mode. For energy matrix \(P\succeq0\), \({\rm tr}(P R^{-1})\le{\rm tr}P\). The trace min-max bound and integration give cost \(2t\sinh^2\kappa_j/[I(1-e^{-2\ell\kappa_j})]\).

For the other test the Gaussian variable stays in the form. When \(s<0\), rotating the entire argument in (8) by \(h\) replaces \(G\) by \(h\cdot G\), standard Gaussian conditional on the fields. Orthogonality and invariance preserve both the Gram and gradient inner products. Differentiate the column in its chosen frame, so only the smaller amplitude enters the temporal derivative. Only \(U(s)\) is differentiated in \(s\). A rotation of the fields alone at fixed noise could change the column.

Both readers identify a valid relaxation in Section 3. The two spatial layers are distinct and the exact sum of the three cost coefficients satisfies
\[
 A^2+B^2+12\min(A^2,B^2)+t=t(L(s)-1)\le t(L(s)+1).
\]
The displayed \(L+1\) bound thus suffices. Integrating \({\rm tr}(U^{-1}U')\) gives \(2\sum_j\kappa_j\), with cost \(t\sum_j\kappa_j/I_+\) in (9). As Kimi and Opus observe, taking this test alone for every prefix gives
\[
 S_m\le(1-e^{-m I_+})^{-12V}
                {\rm Tr}\exp[-m I_+\mathcal L_1/t].
\]
The trace includes its constant. Deleting the Gaussian factor requires a different argument. A block gap of order \(t/M^2\) by itself gives only an exponent of order \(L/M\) at this heat time when \(m=LM\).

For the combined comparison, remove one constant from each spectrum. Split each transfer prefix by the smaller of the two costs and take the same total number of levels from their multiset union. The prefix inequality bounds \(\sum_j(x-B_\ell(\kappa_j))_+\) from above by \(\sum_j(x-\nu_j)_+\) by maximizing over prefix lengths. Integration against the second derivative measure of the decreasing convex function \(e^{-m B_\ell^{-1}}\) gives (1). The clipped version adds a positive atom at the cutoff. The remainder in (11) uses \(S_h\le e^{K(h)}\) at the same spatial size. YM-R165 enters only in estimating that cost from a different spatial size.

### 4. Periods, support and multiplicity

A common one-step component of mass \(e^{-6tV}\) and \(k_1\le e^{12tV}\) give (12) by oscillation contraction without any transfer gap hypothesis. The return density has ratio of upper and lower bounds at most \((1+\delta)/(1-\delta)\). The common normalization \(S_H\) cancels in Rayleigh quotients. Including constants in min-max gives \(\lambda_j(\mathcal L_\ell)\ge c_\delta\lambda_j(\mathcal L_{\ell,H})\). In (14) the scaled marginal energy is \(c_\delta\int|df|^2\,d\mu\). The sufficient period may grow exponentially in \(tV\).

For the normalized heat row and \(y\) of Section 6, truncation leaves norm at least \(1/2\) on mass at most \(4e^{-y}\). Thus \(y'\le-tF((y-H_*)_+/M)/(2D_0)\) with \(H_*=H_0+\log4\). The time down to \(H_*+M\) is bounded by \(2D_0\beta M/t\). Optimizing the remaining quadratic bound gives \(4D_0\beta Mx/t+4\sqrt{D_0}M\sqrt{x/t}\) above \(H_*\) in (15). In Section 7 the conjugated potential costs at most \(9tn\) in the lower bound. The initial row estimate uses \(9t/(1+t)+\log\sqrt{2\pi}<10\). The integral over \(1\le u\le M^4\) costs at most five, with one additional unit for the initial heat time, giving \(\beta=6\).

The two bounds \(q_\ell(k)\le5k/2\) and \(\sqrt{q_\ell(k)}\le k+1/(4\ell)\) give the exponent and the lower integration limit in (16). The latter is positive for \(L>J_*\). To make the eventual Gaussian allowance precise, put \(R=R_{\ell,m}\) and \(P=P_{\ell,m}\). For \(P\le1/100\),
\[
 S_m-1\le 2P+(1+P)(R-1)\le1/40
       \quad\text{if}\quad R-1\le1/202 .
\]
Opus's rounded allowance \(0.005\) is slightly too large for this last inference. It suffices that \(96m^3/(\exp(2m/(5A_0))-1)\le\log(203/202)\), by bounding \(\log R\) and using \(V=8m^3\). This holds eventually. The target follows since \((41/40)^2<53/50\).

The direction justified by Section 6 is from the support bound to (15). The count with a gap is an alternative sufficient input. No reverse implication has been checked. At \(x=tW/M^2\), \(W\le M^2\), fixed \(L\) and \(H_0=O_L(1)\), (15) asks for \(O_L(1+\sqrt W)\) in the log count. In YM-R204 the massive scalar block has a Poincaré coefficient at most \(M^2/(tc^2)\) and a small transfer cost at sufficiently large fixed \(L\). Yet order \(R^4\) independent Hermite coordinates of price \(O(tR^2/M^2)\) give every subset at \(W=O(R^6)\), hence log count at least of order \(W^{2/3}\). Even compression of the spectral projector to the endpoint retains order \(W^{3/5}\) in the log by the endpoint weights in YM-R204 (7)–(8). A localized bump on a slow normal coordinate at distance \(\sqrt{2h}\) with width \(h^{-1/2}\) costs \(O(th/M^2)\) on mass at most \(e^{-h}\). The quadratic support requirement costs order \(th^2/M^2\) for \(1\ll h\le M\) with fixed \(H_0\). This failure in a noncompact scalar control leaves the Wilson question open.

The table records SHA-256 identifiers for the three readings.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R193 | Kimi K3.1 Pro | 5334d28998d42bd1edd677449da7629671b6e608947c69ed90612344479c90e3 | 6b98495b5bc200d7196de6a1e9b0b5bc3b14da2900dd737f94f07558418f3048 |
| R197 | Kimi K3.1 Pro | b10c57e208efa31e2def0a291f46b12c2c99fbd00e9547f59248ea069c51cf13 | bfeff0555899a63c78e779a1fe3b3653045cbddacaa40e10404db4513653dbe4 |
| R197 | Opus 5.5 | b10c57e208efa31e2def0a291f46b12c2c99fbd00e9547f59248ea069c51cf13 | 5e1385c511b07feab2cc5fe80c948dc5befc64d4ca5a840b8572ccb45cbd2a3e |

## Not done / not checked

GAP: no uniform running-coupling coefficient or Wilson multiplicity bound is established. The periodic comparison can require very long rings. These estimates do not construct a continuum measure or establish a physical mass gap.

## Resume here

Compare minimizing energy at prescribed endpoint regression with compressing a spectral projector, as distinguished in YM-R204 and YM-R205. For a one-crossing argument retain the Gaussian trace and seek direct control of the compact heat trace at time of order \(m/t\).
