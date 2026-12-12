# YM-R141 | The one-site spatial transfer of the defining SU(d) action

This appendix proves (9) of `notes/YM-R141-signed-shear.md`. It uses the fixed group and the normalization of (1) there. All claims here have paper status.

## 1. Transfer and constants

On \(\mathcal X=\mathrm{SU}(d)^3\) with probability Haar measure \(\mu\), let
\[
 \begin{split}
 V(X)&=\frac{1}{2d}\sum_{i<j}\|X_iX_j-X_jX_i\|_F^2,\\
 W(X,Y)&=\frac{1}{2d}\sum_i\|X_i-Y_i\|_F^2,\\
 D(X,Y)&=\exp\{-\beta[(V(X)+V(Y))/2+W(X,Y)]\}.
 \end{split}
\]
Here \(F\) denotes Frobenius norm. Each expression follows from
\(1-\Re\operatorname{Tr}(UV^*)/d=\|U-V\|_F^2/(2d)\) for unitaries. Let \(A=D\Pi\) with \(\Pi\) the orthogonal projection averaging simultaneous conjugation of the triple. Both operators are compact, positive semidefinite and self-adjoint on \(L^2(\mu)\), by (3) and commutation of \(D\) with \(\Pi\). The kernel \(D\) is continuous with \(e^{-12\beta}\le D\le1\).

Write \(\lambda_0,\lambda_1\) for the first two eigenvalues of \(D\) in descending order counting multiplicity, allowing zeros. The top is positive and simple. A real maximizer of the Rayleigh quotient that changes sign would improve strictly under absolute value by strict kernel positivity. A nonnegative maximizer has a continuous, everywhere positive version by the eigenfunction equation, which also rules out an orthogonal second maximizer. Thus the positive \(L^2\)-normalized eigenfunction \(\psi_0\) is invariant under simultaneous conjugation. The top survives unchanged in \(A\), and every other eigenvalue of \(A\) lies at most at \(\lambda_1\).

For each \(\epsilon>0\), define
\[
 \begin{gathered}
 p(r)=(1+2\sqrt{3d}/r)^{-6d^2},\qquad
 C_d=3(d^{3/2}+20),\qquad H=3\pi\sqrt d,\\
 h=\left\lceil\max\left(H,\frac{100H^2}{d\epsilon}\right)\right\rceil,
 \quad n=2h,\quad \rho=H/h,\quad s=\frac{\rho^6}{2d C_d^6},
 \quad v=\sqrt{ds/240},\\
 \beta_*=\frac{4}{3s}\log(32p(v)^{-2}),\qquad
 c_{d,\epsilon}=\min\left(\frac12,\frac{3p(\rho)^{n-1}}{4n},
                                     \frac{e^{-24\beta_*}}2\right).
 \end{gathered}                                                    \tag{T1}
\]
We will show that for every \(\beta\ge0\)
\[
                       1-\frac{\lambda_1}{\lambda_0}
                         \ \ge\ c_{d,\epsilon}e^{-\epsilon\beta}.   \tag{T2}
\]
The constants serve an asymptotic implication. Their finite-size values need not be practical.

## 2. Geometry of triples

Use distance \(\operatorname{dist}(X,Y)=\max_i\|X_i-Y_i\|_F\). Every closed ball of radius \(r>0\) has mass at least \(p(r)\). Indeed take a maximal set of centers separated by more than \(r\), whose \(r\)-balls cover \(\mathcal X\). Ambient Euclidean separation in \(\mathbb R^{6d^2}\) is at least \(r\). The disjoint open ambient balls of radius \(r/2\) lie in the ball of radius \(\sqrt{3d}+r/2\), proving the cardinality bound by volumes. Left translation gives equal Haar masses to all the covering balls.

**Claim.** If all three pairwise commutators \(X_iX_j-X_jX_i\) have norm at most \(\delta\le1\), the triple is within \(C_d\delta^{1/3}\) of a commuting triple in \(\mathrm{SU}(d)\).

For \(\delta=0\) there is nothing to do. For \(\delta>0\) set \(u=\delta^{1/3}\) and name the three matrices \(P,Q,R\). Diagonalize \(P\). Cluster eigenvalues into the connected components formed by joining pairs at chordal distance at most \(u\). Collapse every cluster to a representative. This changes \(P\) by at most \(d^{3/2}u\) in Frobenius norm, since any chain can be shortened to at most \(d-1\) links. Between clusters each entry of a commutator with \(P\) has the corresponding original entry multiplied by a difference of modulus greater than \(u\). The off-block parts of \(Q,R\) therefore each have norm at most \(\delta/u\).

Project \(Q,R\) to these diagonal blocks, then round the projections to block unitaries \(Q',R'\). Each changes by at most \(2\delta/u\) from its original value. In fact a singular value decomposition within blocks yields a nearest unitary **among all unitaries** to the projected matrix. In singular vector coordinates, maximizing the real trace against a diagonal nonnegative matrix is achieved at the identity, also for singular matrices. Thus the rounding distance is bounded by the distance from the projection to the original unitary. This argument applies again to the finer blocks below.

The new commutator has norm at most \(\delta+8\delta/u\) by the triangle inequality and unitary invariance. Within the current blocks diagonalize \(Q'\), form \(u\)-clusters there and collapse each cluster as before. The change is at most \(d^{3/2}u\) across all blocks. Using the **pre-collapse** \(Q'\) and its commutator with \(R'\), project and round \(R'\) inside these finer blocks, with change at most \(2(\delta+8\delta/u)/u\). There are no cross entries between the original blocks. The three resulting unitaries commute, since the first is scalar on each original block and the second scalar on each finer block. Every final distance to the original triple, before determinant repair, is at most \((d^{3/2}+20)u\), using \(\delta=u^3,\ u\le1\).

For any such unitary \(M\), with original matrix \(M_0\in\mathrm{SU}(d)\), choose the principal angle \(\theta\) of \(\det M\). The eigenvalues of \(MM_0^*\), telescoping their product, give
\[
 |\theta|\le(\pi/2)|1-\det M|\le(\pi/2)\sqrt d\,\|M-M_0\|_F.
\]
Changing \(M\) to \(e^{-i\theta/d}M\) costs at most \(|\theta|/\sqrt d\) and preserves commutation. Since \(1+\pi/2<3\), this proves the claim.

A commuting triple in \(\mathrm{SU}(d)\) is simultaneously unitarily diagonalizable. For each diagonal matrix choose phases of absolute value at most \(\pi\), whose sum is \(2\pi k\) for an integer \(|k|\le d/2\). Change \(|k|\) distinct phases by \(2\pi\) with the sign needed for sum zero. The new phases are bounded by \(3\pi\). Scaling them by \(t\in[0,1]\) in the common eigenbasis gives a path of commuting triples within \(\mathrm{SU}(d)\) from the identity, with speed at most \(H\) in the stated distance. This step depends on the group. In \(\mathrm{SO}(3)\), half-turns about two perpendicular axes commute but do not lie in one circle of rotations. A common complex eigenbasis alone does not supply the required path inside that group.

## 3. A low-action path and concentration

Set \(\mathcal L=\{V\le s\}\). Every \(X\in\mathcal L\) is within \(\rho\) of a commuting triple by §2 with \(\delta=\sqrt{2ds}\le1\). For \(X,Y\in\mathcal L\) take such approximants and join them via the identity with \(h\) equal parameter steps on each path. Adjacent commuting triples have distance at most \(\rho\). Use \(X,Y\) as actual endpoints and allow every interior vertex to range independently over the \(\rho\)-ball of its commuting vertex.

The perturbed neighboring vertices have distance at most \(3\rho\). At each vertex each commutator has norm at most \(4\rho\), by expanding the two products around the commuting triple. Therefore \(V\le24\rho^2/d\), \(W\le27\rho^2/(2d)\) and the action per step is at most \(38\rho^2/d\). The total is at most \(76H^2/(dh)\le\epsilon\). Integration over the chosen interior balls gives
\[
       D^n(X,Y)\ge p(\rho)^{n-1}e^{-\epsilon\beta}
                      \qquad(X,Y\in\mathcal L).                    \tag{T3}
\]
Only a pointwise choice of path at each fixed pair of endpoints was used.

The trial function equal to the normalized indicator of the \(v\)-ball at the identity gives
\[
 \lambda_0\ge p(v)e^{-\beta s/8}.
\]
Indeed \(V\le24v^2/d\) there and \(W\le6v^2/d\) between two such vertices, so the one-step action is at most \(30v^2/d=s/8\). We also have \(\lambda_0\le1\) and the cruder \(\lambda_0\ge e^{-12\beta}\) by the constant trial function.

If \(\lambda_1<\lambda_0/2\), including \(\lambda_1=0\), (T2) already holds. Otherwise take real orthonormal eigenfunctions \(\psi_0,\psi_1\), both with continuous versions because both eigenvalues are positive. From \(D(X,Y)\le e^{-\beta V(X)/2}\) and the eigenfunction equation,
\[
 |\psi_j(X)|\le 2\lambda_0^{-1}e^{-\beta V(X)/2},\qquad
 \int_{\mathcal L^c}\psi_j^2\,d\mu
        \le4p(v)^{-2} e^{-3\beta s/4}\le\tfrac18
                    \quad(\beta\ge\beta_*,\ j=0,1).                 \tag{T4}
\]
The top function alone satisfies \(\psi_0(X)\le\lambda_0^{-1}\) for all \(\beta\).

## 4. Relative gap and the trace cost

For each positive integer \(k\), symmetry and the eigenfunction equations give the identity
\[
 \lambda_0^k-\lambda_1^k
 =\frac12\iint D^k(X,Y)
 \frac{|\psi_1(X)\psi_0(Y)-\psi_1(Y)\psi_0(X)|^2}{\psi_0(X)\psi_0(Y)}
                 \,d\mu(X)d\mu(Y).                                \tag{T5}
\]
Expanding the square, the two pure terms together give \(\lambda_0^k\) and the mixed term gives \(-\lambda_1^k\). Denominators are positive on a compact set.

For \(\beta\ge\beta_*\) restrict (T5) at \(k=n\) to \(\mathcal L^2\). Half the integral of the squared numerator alone is the determinant of the \(2\)-by-\(2\) Gram matrix on \(\mathcal L\). By (T4), both diagonal entries are at least \(7/8\), and the off-diagonal entry has absolute value at most \(1/8\) by orthogonality and Cauchy on the complement. The determinant is at least \(3/4\). Use (T3) and \((\psi_0(X)\psi_0(Y))^{-1}\ge\lambda_0^2\). Upon division by \(\lambda_0^n\), the additional factor \(\lambda_0^{2-n}\) is at least one. The inequality \(1-z^n\le n(1-z)\) on \([0,1]\) now gives the second constant in (T1). For \(0\le\beta\le\beta_*\) take \(k=2\) on the full space. Put \(z=\lambda_1/\lambda_0\). On the full space the squared numerator integrates to \(1+1-2\langle\psi_0,\psi_1\rangle^2=2\). The factor \(1/2\) in (T5) makes this exactly one. Since \(D^2(X,Y)\ge e^{-24\beta_*}\), the reciprocal denominator bound and division by \(\lambda_0^2\) give
\[
             1-z^2\ge e^{-24\beta_*},\qquad
             1-z\ge e^{-24\beta_*}/2 .
\]
As a separate check, \(k=1\) on the full space gives \(1-z\ge e^{-12\beta}\lambda_0\ge e^{-24\beta}\). Either estimate suffices for (T2).

Finally set \(N=N_m=8m^4\) and write the eigenvalues of \(A\) as \(\lambda_0,\alpha_1,\alpha_2,\ldots\). They are nonnegative, \(\alpha_i\le\lambda_1\), and \(\sum_i\alpha_i^2\le1\) by the Hilbert–Schmidt norm of the bounded kernel. Let \(z_k=\sum_i(\alpha_i/\lambda_0)^k\). Since the ring lengths are \(N\) and \(2N\), using precisely the same \(A\), we get
\[
 \begin{split}
 E_m &=2\log(1+z_N)-\log(1+z_{2N})\\
     &\le 2z_N\le 2\lambda_0^{-2}(\lambda_1/\lambda_0)^{N-2}\\
     &\le 2e^{24\beta}
       \exp\{-c_{d,\epsilon}(N-2)e^{-\epsilon\beta}\}.
 \end{split}
\]
This proves (9) only for the terminal ring. The power \(N\) here is the entire four-volume. No comparable estimate on a growing transverse box follows.
