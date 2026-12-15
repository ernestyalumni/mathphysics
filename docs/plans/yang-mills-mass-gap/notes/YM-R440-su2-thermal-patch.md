# YM-R440. Two SU(2) thermal patches with different symmetry constraints

## Result

On the periodic spatial \((1,1,2)\) graph of YM-R419, there is a two-loop thermal patch where the leading patch vector changes from a single-site character to a coherent two-site sum. A different two-loop patch, made of the x and y self-loops at the same site, admits no such rotation when both link spins are restricted to \(j=0,1/2\). These statements follow from exact symmetries and a first magnetic derivative. They give an \(SU(2)\) target for the local density method of YM-R434 and YM-R437.

Write \(A(s)=D^{1/2}\exp(sM)D^{1/2}\) on the physical space. Here \(M\) sums the six indexed plaquettes with weight \(\operatorname{Tr}U_p/2\), and \(D\) is the product of normalized single-link temporal Wilson convolutions. A scalar normalization of the spatial weight does not change the normalized thermal density. Use \(n\ge1,\ t>0\), and
\[
                         \rho_n(s)=A(s)^n/\operatorname{Tr} A(s)^n.
\]
Extend the physical density by zero to the full link tensor product before reducing to a patch. All claims hold either in the full link space or with the same gauge-invariant \(j\le1/2\) projector on each link on the two sides of every transfer step. In the latter case the partial density uses that transfer.

## Labels

**Conjectured** under the program's review convention. This is a paper proof proposal and an exact design target. A cross-family derivation and a numerical attachment are separate.

## Evidence

### 1. Inversions on the collapsed directions

Index the two sites by \(i=0,1\), the other by \(1-i\). Write their self-loops as \(X_i,Y_i\) and their distinct positive z bonds as \(Z_i\). The x-y plaquette is \([X_i,Y_i]\). An x-z plaquette is \(X_i Z_i X_{1-i}^{-1} Z_i^{-1}\); likewise for y-z.

Invert both X loops at once. This preserves each plaquette trace. For the commutator use that \([X^{-1},Y]=X^{-1}[X,Y]^{-1}X\); for the x-z plaquette use that
\(X_i^{-1}Z_i X_{1-i}Z_i^{-1}\) is a cyclic permutation of the inverse of the original product. In \(SU(2)\), the trace is real and equals the trace of the inverse. The y-axis inversion follows by the same identities. Inversion on a self-loop commutes with site conjugation and with the central electric convolution. The two inversions commute with \(A(s)\) and the electric spin projectors. The two x- and y-center sign flips on the appropriate loop pairs also commute. Each global symmetry here is a tensor product of transformations on the selected patch and its complement. The patch density commutes with the corresponding restricted transformations.

### 2. Same-site patch at low spin

For one collapsed loop, the \(j=0\) mode is a parity-even \(V_0\) under site conjugation. The \(j=1/2\) matrix elements decompose as \(V_0\oplus V_1\), both odd under multiplication of that loop by \(-1\). Their inversion eigenvalues are respectively \(+\) and \(-\): in the quaternion representation they are the scalar coordinate and the three vector coordinates. Compress the patch on \(X_i,Y_i\) to those five modes per link. The gauge group on the patch acts by the same site conjugation on both loops.

The two center parities distinguish which loops carry \(j=1/2\). The two inversion eigenvalues then distinguish whether each loop carries \(V_0\) or \(V_1\) under conjugation. For any such ordered pair \(V_a,V_b\), each total-spin \(V_J\) occurs once in \(V_a\otimes V_b\). Thus the simultaneous irreducible decomposition for the gauge action, parities and inversions is multiplicity-free. By Schur's lemma the restricted density is scalar on each of these blocks. Individual block weights can still depend on \(s\). A rotation within the would-be repeated total-spin copies cannot improve the thermal objective, since the inversion and center constraints force the density matrix to be diagonal in that fixed block basis.

As an explicit check, with both loops center-odd the total-spin zero copies arise from \(V_0\otimes V_0\) and \(V_1\otimes V_1\). They have inversion signs \((+,+)\) and \((-,-)\). The three total-spin one copies have signs \((+,-),(-,+),(-,-)\). This is a check for a reader that keeps gauge symmetry and center parity but overlooks inversion.

### 3. Two-site patch and exact off-diagonal derivative

Choose the patch of \(X_0,X_1\). In its gauge-singlet, total x-center-odd sector, consider the two orthonormal patch vectors
\[
                 e_0(X_0,X_1)=\chi(X_0),\qquad
                 e_1(X_0,X_1)=\chi(X_1),\qquad
                 \chi=\operatorname{Tr}_{1/2}.
\]
They have the same restricted inversion sign. Translation by one site in z interchanges them while preserving the transfer. The real two-by-two submatrix of the reduced density therefore has equal diagonals and equal off-diagonals. These symmetries persist even if other patch modes with the same charges exist.

Let \(c_n(s)\) denote the unnormalized off-diagonal entry. Write \(w=a_1(t)^n=[I_2(t)/I_1(t)]^n\), \(Z_{\rm ext}=\operatorname{Tr} D_{\rm ext}^n\) on physical states of the exterior consisting of the two y loops and the two z bonds, and \(Z_0=\operatorname{Tr} D^n\) on the full physical space in the chosen cutoff convention. The two separate site singlets \(e_0,e_1\) leave the exterior gauge action unchanged. At zero spatial coupling the off-diagonal is zero. Then
\[
 \boxed{\displaystyle
             c_n'(0)=\frac n2\, w Z_{\rm ext}, \qquad
 \left.\frac{d}{ds}
          \frac{c_n(s)}{\operatorname{Tr}A(s)^n}\right|_{s=0}
                       =\frac n2\,w\frac{Z_{\rm ext}}{Z_0}.}    \tag{1}
\]
To calculate it, expand the derivative as
\[
             (A^n)'(0)=\sum_{a=0}^{n-1}
                     D^{a+1/2} M D^{n-a-1/2}.
\]
Both patch states have electric multiplier \(a_1(t)\). In the exterior trace choose an electric eigenbasis after imposing the gauge constraints, so the left and right exterior factors combine to the same \(D_{\rm ext}^n\). Neither x-y commutator can contribute to the patch matrix element because one x loop is absent from its trace. The y-z faces are also orthogonal to this matrix element. Each x-z face contributes exactly \(1/4\) times the exterior identity. Indeed
\(\int \chi(X)X\,dX=\int \chi(X)X^{-1}\,dX=\mathbf1/2\) by fundamental orthogonality, and the Z factor then cancels. There are two x-z faces. This calculation distinguishes their indexed appearances even on the collapsed torus.

The retained x-center-odd direction \((e_0+e_1)/\sqrt2\) has normalized thermal gain \(c_n(s)/\operatorname{Tr} A(s)^n\) relative to retaining either \(e_0\) or \(e_1\). Both choices cost one gauge-singlet vector. A common projector on any orthogonal set of other joint blocks may be added to both. The calculation concerns this two-dimensional tested subspace and does not assume it is the entire center-odd sector at higher spins.

### 4. Explicit positive interval from a trace remainder

For each product coefficient of \(A(s)^n\), Schatten Hölder with \(2n\) factors \(D^{1/2}\), interleaved with bounded \(M\) powers, bounds its trace norm by \(Z_0\,6^k\) times the series weights, summed over ordered powers of total degree \(k\). The weight sum is \(n^k/k!\). The same argument works with the extra spin projectors of the regulated transfer, since they commute with D and are contractions. The off-diagonal is a trace against the bounded insertion \(|e_1\rangle\langle e_0|\otimes \mathbf1\) on the physical space. It has norm at most one. For real s,
\[
 \big|c_n(s)-s c_n'(0)\big|
       \le Z_0\big(e^{6n|s|}-1-6n|s|\big).
\]
Put \(g=w Z_{\rm ext}/Z_0\). This lies in \((0,1]\), since the full electric trace includes the states with patch vector \(e_0\) and an arbitrary physical exterior state. For \(0<s\le g/(72 e n)\), the remainder is at most \(Z_0\,n g s/4\). In this range \(c_n(s)\ge Z_0\,n g s/4>0\). Also \(A(s)\preceq e^{6|s|}D\); ordered eigenvalue comparison gives
\[
         \frac{c_n(s)}{\operatorname{Tr}A(s)^n}
                    \ge \frac{n g s}{4}\,e^{-6ns}.
\]
For negative \(s\) of the same small magnitude the tested off-diagonal is strictly negative and the minus combination gives the corresponding gain. Neither sign claim extrapolates to a larger interval.

For the \(j\le1/2\) regulated transfer the electric polynomials are particularly short. The exterior has one y loop per site and the distinct two z bonds. With no excited z bond the local invariant counts are \(1,1\) for absence or presence of the y loop. With both z bonds excited the counts are \(1,2\). Hence
\[
             Z_{\rm ext}=(1+w)^2+w^2(1+2w)^2,\qquad
             Z_0=(1+2w+2w^2)^2+w^2(1+4w+5w^2)^2 .
\]
The latter is the R419 full retained polynomial. The formulas also specify a failure check: removing an x-z face divides the slope in (1) by two, while replacing both by a face independent of one patch loop makes it zero.

## Not done / not checked

GAP: This gain concerns a single thermal expectation at n in a collapsed, fixed spatial geometry. It does not give either repeated trace of a fitted patch, a physical seed, or an isotropic continuum estimate. The forward numerical attachment should reuse the separately assigned R420 magnetic moments. Verify the equal diagonals, exact positive slope at each registered temporal period, and the same-site inversion selection rule before optimizing or contracting a fitted transfer. Keep projectors, electric regulator, repeated contraction and full-trace error as separate recorded inputs.
