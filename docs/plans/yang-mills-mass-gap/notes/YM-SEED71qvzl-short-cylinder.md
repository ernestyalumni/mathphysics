# YM-SEED71qvzl. A common short-cylinder approximation for the full signed response

## Result

Consider the isotropic fundamental SU(2) Wilson transfer \(T\) of SEED71qvzf (3) on the raw Haar spatial slice of side \(2m\), with \(m\ge\beta\to\infty\). Write
\[
 N=(2m)^3,\quad C=T^m,\quad \lambda=\|T\|,\quad
 b=\lceil512\beta^{1/3}\rceil,\qquad
 D=\left\lceil\exp(N\beta^{-1/12}\log^2\beta)\right\rceil .
\]
There is a positive semidefinite approximation \(\widehat C\) of rank at most \(2D=\exp(o(N))\) built out of short cylinders. It satisfies
\[
               \|C-\widehat C\|_1\le \lambda^m \beta^{-140N},       \tag{1}
\]
where the subscript denotes trace norm. Section 2 gives a deterministic selection rule using the true diagonal maximum of each successive residual. Section 3 gives a separate construction with D independent random product inputs and failure probability at most \(e^{-N}\) for sufficiently large parameters. This is a probability over basis selection only. Both use exact arithmetic and exact Wilson contractions.

For **any** nonnegative self-adjoint generator W killing the constant 1, put
\[
 S_t=e^{-tW},\qquad C_t=S_{t/2}C S_{t/2},\qquad
 K_C(t)=2\log\operatorname{Tr} C_t-\log\operatorname{Tr} C_t^2 .
\]
The same approximation, independent of W, satisfies
\[
 \sup_{t\ge0}|K_C(t)-K_{\widehat C}(t)|
   +\int_0^\infty |K_C'(t)-K_{\widehat C}'(t)|\,dt
       \le \beta^{-100N}.                                         \tag{2}
\]
This controls the error in the **normalized signed response inside the unresolved interval** of SEED71qvzk as well. It does not bound the response of the approximating matrix. For the Poisson cut take the tree change of variables of SEED71qvzg §1 and let W act on the pivot coordinates, with identity on the forest factor in the semigroup. Both transfers have range constant on that forest. The generator of SEED71qvzi on raw links also qualifies.

Once the inputs have been chosen, the matrix data require ordinary cylinders of lengths at most \(4b\), and for a specified smoothing time one pair of length-b cylinders joined by the specified seam, understood as an operator pairing if it has no pointwise kernel. The spatial size and coupling are unchanged. Matrix powers account for the long time. This result bounds the number of external states and the cylinder lengths. It gives no cost bound for computing one entry or finding a maximizing field.

## Labels

**Conjectured** pending independent review. **Source-claims** for the correlated trial estimate and the Wilson transfer. Author-side readers checked the shorter collar, determinant, product test and integrated derivative estimates. Paper only. No sample was drawn and no numerical accuracy is assumed.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 20270cb31:"$N/YM-SEED71qvzf-spectral-cubature.md"
git show 20270cb31:"$N/YM-SEED71qvzj-dressed-slice.md"
git show 20270cb31:"$N/YM-SEED71qvzk-two-end-scores.md"
~~~

### 1. A spectral cutoff from the correlated trial

Let \(U=T/\lambda\) with eigenvalues \(u_i\) in decreasing order, counted with multiplicity. With \(h=\lceil20\beta^{1/4}\rceil\) we have
\[
       \log\operatorname{Tr} U^h\le C_0 N\beta^{-1/12}\log\beta .
                                                                    \tag{3}
\]
Here the period h can be shorter than m. In SEED71qvzj §§1–5 all coordinates are unchanged on the same spatial slice. Each of the two normal collars, including incident faces, reaches at most \(2\lfloor\beta^{1/4}\rfloor+O(1)\) from its own end. The two sets are disjoint before identification. All normal strips used in (6) there fit in the new period, and SEED60 (1) is valid for arbitrary periods. No estimate sums over repeated time images. The mixed feature derivative uses the spectral half power for odd h as well. Thus the fixed-tolerance version of that proof gives a projection P of log rank at most the right side of (3) up to constants with
\(\operatorname{Tr}P T^h\ge Z_h/2\).
Now \(\operatorname{Tr}P U^h\le\operatorname{rank}P\), proving (3).

With
\[
        a=N\beta^{-1/3}\log\beta,\qquad d=\#\{i:u_i\ge e^{-a}\},
\]
it follows that for sufficiently large parameters
\[
 \begin{split}
  \log d &\le ha+\log\operatorname{Tr} U^h
                  \le C_1N\beta^{-1/12}\log\beta\le\log D,\\
  \sum_{i>d}u_i^b &\le e^{-(b-h)a}\operatorname{Tr}U^h
                                                \le\beta^{-500N}.
 \end{split}                                                       \tag{4}
\]
There is room to remove two steps in the exponential estimate. The strict separation between h and b and the \(\log\beta\) in a matter here.

We use the normalization of qvzf, so \(0<T(x,y)\le1\) with probability Haar. Also
\[
      1\ge\lambda\ge\langle 1,T1\rangle\ge\beta^{-12N},\qquad
                 \langle1,U^m1\rangle\ge\lambda .                  \tag{5}
\]
For the first lower bound restrict the \(7N\) links in the two spatial slices and the joining time links to chord balls of radius \(\beta^{-1/2}\) about identity. Each Haar volume is at least \(c\beta^{-3/2}\). The total scaled action is at most \(48N\) by summing the four chords, including the half magnetic weights. For the second, an \(L^2\)-unit top eigenfunction \(\phi\ge0\) can be chosen by kernel positivity. Then \(\lambda=\langle\phi,T\phi\rangle\le\langle1,\phi\rangle^2\) and the spectral theorem applies.

### 2. A deterministic selection by residual diagonals

Work first with \(U^b\), or equivalently scale every kernel by \(\lambda^b\) and work with \(T^b\). In a Hilbert feature space use
\[
            v(x)=U^{(b-2)/2} U(x,\cdot).
\]
It is continuous as a vector. Its Gram kernel is \(U^b\), its squared norm is at most \(\lambda^{-2}\), and its squared tail after projection onto the first d eigenfunctions is at most
\(\lambda^{-2} e^{-(b-2)a}\), uniformly in x.

Starting from the empty span, at each step choose a configuration x maximizing the **squared distance** of \(v(x)\) to the span of the previously chosen vectors. Stop at zero or after \(2D\) steps. All maximized distances are determined by the length-b kernel and the previous Gram matrix. Compactness ensures existence. Fix ties by lexicographic minimization in real coordinates. The projected Gram kernel is the positive Nyström approximation. For the original kernel let V have columns \(T^b(\cdot,x_i)\), let \(G_{ij}=T^b(x_i,x_j)\), and set
\[
                      A=V G^\dagger V^* .                         \tag{6}
\]
The dagger is the inverse on the positive space, extended by zero. The residual \(T^b-A\) is positive semidefinite.

If selection reaches \(2D\) points, the determinant of their Gram matrix in the normalized feature is the product of the successive maximized squared distances. Each eigenvalue is at most \(2D\lambda^{-2}\). All but at most D are at most \(2D\lambda^{-2} e^{-(b-2)a}\) by the rank-d projection and the trace bound on the complementary Gram. The squared distances decrease. Thus even the final maximum after projection is at most
\[
                   2D\lambda^{-2}e^{-(b-2)a/2}\le\beta^{-200N}.
\]
The same bound is immediate at premature termination. Integrating the residual diagonal equals its trace by the feature formula. We have proved
\[
                 0\preceq T^b-A,\qquad
          \operatorname{Tr}(T^b-A)\le\lambda^b\beta^{-200N}.       \tag{7}
\]
No eigenfunction or value of \(\lambda\) enters the selection rule.

### 3. Random product inputs and a fixed ridge

An alternative avoids the global maximization. Use a real orthonormal spherical harmonic basis up to degree \(L=m^5\) on each of \(n=3N\) raw links. In each of D columns take the tensor product of n independent vectors of independent standard real Gaussian coefficients. All draws are independent between columns. Denote this column operator by \(\Omega\) and the tensor space projection by P. With
\[
 V=T^b\Omega,\qquad G=\Omega^* T^b\Omega,\qquad
 \nu=\beta^{-(12b+300)N},\qquad A=V(G+\nu I)^{-1}V^*,
                                                                    \tag{8}
\]
we obtain (7) with probability at least \(1-e^{-N}\). The ridge in (8) can be dropped if the pseudoinverse is used. We give the proof because an unweighted bound on the size of the tensor columns can cost \(\exp(CN\log m)\), too large when m grows exponentially in \(\beta\).

Let E be the d-dimensional top spectral subspace of U from §1. First,
\(\|Pz\|\ge1/2\) for every unit \(z\in E\). In a single input link at fixed other links and temporal links, the kernel integrand is a constant at most one times \(\exp(v\cdot u)\), \(|v|\le3\beta\), by its four half and one full incidences. Taylor through degree L incurs at most \(e^{3\beta}(3\beta)^{L+1}/(L+1)!\). The polynomials restrict to the selected harmonic space. Orthogonal projection in this link therefore gives at most the same Hilbert–Schmidt error after integration. Summing the n squared errors for the commuting projections bounds \(\|(I-P)T\|^2\) in operator norm by \(n e^{-c m^5\log m}\). On E the inverse T has norm at most \(e^a/\lambda\), which proves the assertion by (5).

Let \(J:\mathbb R^d\to E\) be an orthonormal identification and \(L_0=J^*\Omega_{:d}\) the top coefficients of the first d columns. For a fixed unit \(z\in E\) and one independent column \(\omega\),
\[
 E|\langle z,\omega\rangle|^{-1/2}
                  \le C^n\|Pz\|^{-1/2},\qquad C=E|g|^{-1/2}<2
\]
with g standard real normal. In fact for a nonzero real matrix B and standard Gaussian vector G, apply convexity of \(x^{-1/4}\) to the squared singular values normalized by \(\|B\|_F^2\) to get
\(E\|BG\|^{-1/2}\le C\|B\|_F^{-1/2}\).
Iterate over the n contractions, using the Frobenius norm on remaining indices. For each of the first d projected columns choose a measurable unit normal in E to all the others in this square matrix. Conditional on the others the same estimate applies. A union bound gives, except with probability at most \(d\sqrt2\,2^n e^{-6N}\le e^{-2N}\), all d distances from their other-column spans at least \(e^{-12N}\). The rows of the inverse are the dual vectors, so
\[
                        \|L_0^{-1}\|\le\sqrt d\,e^{12N}.
\]
All calculations use the real spectral space, which exists since T is real symmetric.

The product vectors are isotropic on the chosen tensor space. Thus
\[
 E\|(I-JJ^*)U^{b/2}\Omega_{:d}\|_{\rm HS}^2
                  \le d\sum_{i>d}u_i^b\le d\beta^{-500N}.
\]
By Markov the squared norm is at most \(\beta^{-400N}\) except with probability \(d\beta^{-100N}\). This step charges the **filtered** tail directly, independently of the unweighted column norms.

Normalize (8) by \(\lambda^b\). Completing a least-squares square gives the following identity for the positive residual,
\[
 \frac{\operatorname{Tr}(T^b-A)}{\lambda^b}
  =\inf_X\left\{\|U^{b/2}-U^{b/2}\Omega X\|_{\rm HS}^2
                         +\nu\lambda^{-b}\|X\|_{\rm HS}^2\right\}.    \tag{9}
\]
The maps X go from the slice into \(\mathbb R^D\). Equivalently minimize on each input vector, which also proves positive order. Use \(X=(L_0^{-1}J^*,0)\) stacked with zero rows. This matches the E component exactly. The residual on \(E^\perp\) of the **input** has squared norm \(\sum_{i>d}u_i^b\), and on E it has squared norm at most \(\beta^{-400N}d e^{24N}\). The ridge costs at most \(\beta^{-300N}d^2 e^{24N}\) by (5). This proves (7) with the stated failure bound. Selection never needs d or E. This argument uses continuous Gaussian inputs. No finite-bit or numerical stability guarantee follows from the probability bound alone.

### 4. Reconstruction using the same spatial box

Take \(q=\lfloor m/(2b)\rfloor\ge1,\ r=m-2qb<2b\) and set
\[
                       \widehat C=A^q T^r A^q .                   \tag{10}
\]
Thus \(\widehat C\) is positive semidefinite, for either choice of A. In the product with normalized factors \(A/\lambda^b,\ U^r\), every factor is a contraction. Telescoping and (7) give trace-norm error at most \(2q\beta^{-200N}\) from \(U^m\). This proves (1), since \(\log m=o(N)\). We do not require that \(\widehat C\preceq C\).

For either method put \(A=V H V^*\) using (6) or (8), and
\[
 H_q=H^{1/2}(H^{1/2}V^*V H^{1/2})^{q-1} H^{1/2},\qquad
 B=H_q(V^*T^r V)H_q .
\]
Then \(A^q=V H_q V^*\) and the matrix
\[
                        B^{1/2}V^* S_t V B^{1/2}                  \tag{11}
\]
has the nonzero spectrum of \(\widehat C_t\), including multiplicities. The corresponding two traces are exact. The ordinary matrices G, \(V^*V,V^*T^r V\) use lengths \(b,2b,2b+r\) with the selected boundary evaluations or product inputs. Only \(V^*S_tV\) varies along the path. Its derivative at \(t>0\) inserts \(-W S_t\). In particular the signed calculation has a single fixed set of columns across all t, with no retuning from one shell to the next.

### 5. Passing through both normalizers

Here is a trace-norm continuity estimate that allows any nonnegative self-adjoint W fixing the constant via its semigroup. First compare positive trace-class X with \(X+D_0\) for a positive trace-class increment \(D_0\). Write \(X_t=S_{t/2}XS_{t/2}\), \(D_t=S_{t/2}D_0S_{t/2}\), \(d_0=\operatorname{Tr}D_0,\ c=\langle1,X1\rangle>0\). We claim
\[
 \int_0^\infty|K'_{X+D_0}(t)-K'_X(t)|\,dt
                        \le 10d_0/c+2(d_0/c)^2 .                 \tag{12}
\]
For the first log write the difference as \(\log(1+\operatorname{Tr}D_t/\operatorname{Tr}X_t)\). Both traces decrease and the denominator is at least c. The quotient has total variation at most \(2d_0/c\) by the product rule. Include multiplicity two.

For the second log set
\[
 x=\operatorname{Tr}X_t^2,\qquad y=\operatorname{Tr}D_t^2,\qquad
 z=\operatorname{Tr}X_tD_t.
\]
Then \(x\ge c^2,\ 0\le y\le d_0^2,\ 0\le z\le d_0\sqrt x\). We have \(-x'=2\|W^{1/2}X_t\|_{\rm HS}^2\), similarly for y, and \(|z'|\le\sqrt{(-x')(-y')}\) by differentiating both factors and using Hilbert–Schmidt Cauchy. Indeed the cross derivative is minus twice the real part of \(\operatorname{Tr}(X_t W D_t)\). These identities hold for \(t>0\) by boundedness of \(W S_{t/2}\), with the zero endpoint taken by trace-norm continuity. Consequently
\[
 \int |z'|/x\le
   \left(\int(-x')/x^2\int(-y')\right)^{1/2}\le d_0/c,\qquad
 \int z(-x')/x^2\le 2d_0/c ,
\]
over positive t. The variation of \(y/x\) is at most \(2(d_0/c)^2\). Apply these estimates to \(\log(1+(y+2z)/x)\) to obtain (12). Pointwise, the sum of the two log errors with multiplicities is bounded by \(4d_0/c+(d_0/c)^2\) directly.

Finally take \(X_1=C/\lambda^m,\ X_2=\widehat C/\lambda^m\). With \(E=X_1-X_2=E_+-E_-\), compare each to the common positive upper operator \(X_1+E_-=X_2+E_+\). The two increments have total trace \(\|E\|_1\le\beta^{-140N}\). Both denominators c are at least \(\lambda-\beta^{-140N}\) by (5). This proves (2) with room in the exponent. No assumption on a discrete smoothing spectrum or on its commutation with T has been used.

### 6. The signed total from just two matrices

For the original Poisson path or the raw heat path, the limiting operator at infinite smoothing has rank one and positive trace. For Poisson this holds on the subspace constant on the forest, which contains the range of both transfers. Thus the signed integral of the inward response is \(K_C(0)\). For an arbitrary W in (2) a larger nullspace can leave a nonzero terminal cost.

For this total, even the length \(2b+r\) data and the moving seam can be removed. Use only G and \(G_2=V^*V\), the b and \(2b\) cylinders in (6) or (8). Let \(\rho_i\) be the eigenvalues of \(H^{1/2}G_2H^{1/2}\) in decreasing order, including all multiplicities. Define
\[
 p=m/b,\qquad
 K_* = 2\log\sum_i \rho_i^p-\log\sum_i \rho_i^{2p}.
\]
Here p is real. Then for sufficiently large parameters
\[
                         |K_m-K_*|\le\beta^{-180N}.                \tag{13}
\]
Indeed \(\rho_i\) are the eigenvalues of A up to zeros. Pad the list with zeros. By (7) and the min–max principle, \(0\le\rho_i/\lambda^b\le u_i^b\), and the differences sum to at most \(\beta^{-200N}\). Raising to p or \(2p\) costs at most \(2p\) times this error in the sum, since both powers are at least one. Both exact scaled sums are at least one. Taking logs and canceling the common scale proves (13). This argument uses only scalar powers of ordered eigenvalues.

For the random selection with the fixed ridge there is also an absolute input precision guard. Suppose the real symmetric input matrices are enclosed with operator norm errors at most
\[
                    \epsilon=\nu\,\beta^{-(12b+160)N}
\]
each. Entrywise absolute errors \(\epsilon/D\) suffice. Form the generalized eigenvalues of the approximate \(G_2\) against the approximate \(G+\nu I\), and clip negative results to zero. Evaluate the same expression for \(K_*\) with those values. The error from the true \(K_m\) is at most \(\beta^{-140N}\) on the success event for (7), assuming exact operations on the approximate matrices.

To see this, on unit vectors the original denominator is at least \(\nu\) and its perturbation is at least \(\nu/2\). The original Rayleigh ratios are in \([0,\lambda^b]\) because \(A\preceq T^b\). Their perturbations therefore cost at most \(4\epsilon/\nu\) in absolute value. Generalized min–max and clipping preserve that bound for the ordered eigenvalues. Divide by \(\lambda^b\ge\beta^{-12Nb}\). The resulting error is at most \(4\beta^{-160N}\) per entry. On \([0,1+4\beta^{-160N}]\) the powers p and \(2p\) have derivative at most \(4p\) eventually, since \(m\beta^{-160N}\to0\). The sum error is at most \(16Dp\beta^{-160N}\le\beta^{-150N}\) for large parameters. Apply the same log bound as in (13). This prices errors **given** the two enclosures. Constructing such enclosures for the interacting integrals, sampling finite-bit inputs and directed evaluation of the matrix expression all require additional work.

A direct target for these two matrices can be stated on their excited counting function. Let
\[
   e_i=p\log(\rho_1/\rho_i),\qquad
   n_A(y)=\#\{i\ge2:e_i\le y\},
\]
taking infinity for a zero eigenvalue. Then
\[
 S=\int_0^\infty e^{-y} n_A(y)\,dy,\qquad
 Q=\int_0^\infty 2e^{-2y} n_A(y)\,dy,\qquad
 K_*=2\log(1+S)-\log(1+Q).
\]
These are finite sums by termwise integration. A strict limiting margin below 0.061 for this expression suffices for the thermal threshold on the same family. For example \(S\le0.03\) suffices. The stronger requirement on S is not necessary. Using only the second eigenvalue gives \(S\le(2D-1)e^{-e_2}\) for a list of length at least two. That estimate pays for the full rank even when only a few states are close to the top.

## Consequence and remaining estimate

For the original Poisson path, write \(\widehat{\mathcal R}(x)=-t K_{\widehat C}'(t)\). For **every measurable subinterval or subset** I of positive x,
\[
      \int_I |\mathcal R_P-\widehat{\mathcal R}|\,d\log x
                                                   \le\beta^{-100N}.
\]
In particular, the same bound holds for the difference of positive parts. To upper bound the active-band integral of SEED71qvzg, it suffices to integrate the positive part of the matrix response on the band \(0.0305-\beta^{-100N}\le K_{\widehat C}\le0.061+\beta^{-100N}\) and add the error. The band is enlarged because membership can change. For the signed total of this path the two matrices of §6 suffice.

**GAP.** These bounds pay the transfer reduction and passage through the normalizers. The short-cylinder entries still depend on all spatial links and the retained dimension can be extremely large. There is no upper estimate here for the signed matrix integral itself, no practical contraction or directed rounding result, and no proof of the physical thermal premise or a continuum mass gap.
