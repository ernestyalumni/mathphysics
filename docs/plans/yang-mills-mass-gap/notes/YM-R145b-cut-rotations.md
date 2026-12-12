# YM-R145b | Local rotations at the cuts can lower the Wilson angle bound

## Result

The one-copy criterion of YM-R145 can discard changes in the two singular-vector bases. A finite list of local replacement rules gives a positive semidefinite least-squares problem on the same period-\(m\) torus with two weakened layers.
Only opposite-arc expectations of local forces are needed in (6). For specified local replacement rules, the criterion uses no slab kernel, partition ratio or fitted wave function as input.
For defining \(\mathrm{SU}(2)\) a rotation of an isolated link independent of its surroundings gives no gain. A rotation using its incident spatial plaquettes gives a strict gain at each fixed even geometry except possibly for isolated positive bare couplings.
With arbitrary dependence on the other links of the cut, some such correction improves the finite criterion at every \(\beta>0\).
In an analytic example with \((2m)^3\) independent columns, the raw rank-one overlap tends to zero while one rotation coefficient gives an asymptotically exact upper bound on the cost tending to zero.
There is no proved lower bound on the size of the Wilson improvement uniform in \(m,\beta\), or physical seed.

## Labels

**conjectured** for the analytic arguments here and in `ledger/evidence/YM-R145b/wilson.md` and `ledger/evidence/YM-R145b/columns.md`. The strict finite gain concerns the length of a path of kernels. It need not change the verdict of any fixed threshold test. The example concerns a different model.

## Evidence

### 1. Remove rotations of the endpoint operators

Use the setup of `notes/YM-R145-layer-angle.md` §§1–3. In a periodic Wilson lattice of time length \(m\ge2\) and spatial side \(B=2m\), give two specified time steps the electric coupling \(s\beta\) and leave all other plaquettes at \(\beta\ge0\). Positive links carry independent probability Haar in the reference measure. Let \(T_s\) be one such transfer step including the two spatial half weights \(w\) and \(T=T_1\). For nonnegative gaps \(a+b=m-2\), put
\[
   X_s=T^{a/2}T_sT^{b/2},\qquad n_s=X_s/\|X_s\|_2,\qquad
   P_m=Z_{2m}/Z_m^2=e^{-K_m}.
\]
Here \(\|\cdot\|_2\) denotes Hilbert–Schmidt norm on the real space of operators on the spatial \(L^2\) space. The partition functions \(Z_j\) have ordinary couplings throughout, the indicated time period and unchanged spatial side. The endpoint \(n_0\) has rank one and \(n_1=T^{m/2}/\sqrt{Z_m}\) satisfies \(\operatorname{Tr}((n_1n_1^*)^2)=P_m\).

Let \(L_s,R_s\) be continuous families in operator norm of bounded real skew-adjoint operators. Define
\[
       D_s=n_s'+L_s n_s+n_s R_s^*,\qquad
       \ell_{L,R}=\int_0^1\|D_s\|_2\,ds .
 \tag{1}
\]
Then for every \(q>0\)
\[
        \ell_{L,R}\le\arccos(e^{-q/4})
                     \quad\Longrightarrow\quad K_m\le q .            \tag{2}
\]
To see this, solve \(U'_s=U_sL_s,\ V'_s=V_sR_s\) with identity initial values. The iterated integrals converge in norm by the exponential series. The solutions are orthogonal, as follows by differentiating \(U_s U_s^*\) and by uniqueness of the linear equation for \(U_s^*U_s\), and likewise for \(V_s\). The path \(U_s n_s V_s^*\) has derivative \(U_s D_s V_s^*\). Its starting vector is rank one and the final operator has the singular values of \(n_1\). Its actual endpoint inner product may have either sign. When the length is below \(\pi/2\) that product is at least the cosine of the length by the unit-vector angle bound. Its absolute value is at most the largest singular value of \(n_1\), whose fourth power is at most \(P_m\). This proves (2). No kernel positivity is asserted after rotation.

### 2. Local trial operators

From now on \(a,b\) are even, so the two arcs in the moments appendix of YM-R145 have ordinary cut configurations \(x,y\). The left and right ends of each arc are \(x\) and \(y\) after reversing the second one. In arc order there are \(a/2\) ordinary steps, one weakened step, and \(b/2\) ordinary steps. For arc \(i=1,2\), write \(M_{i,s}(x,y,\omega_i)>0\) for its unnormalized Boltzmann weight with interior variables \(\omega_i\). Each end carries **half** its spatial action. Then
\[
 \int M_{i,s}(x,y,\omega_i)\,d\omega_i=X_s(x,y),\qquad
 d\mathbb P_s=
   \frac{M_{1,s}M_{2,s}}{\|X_s\|_2^2}\,d\nu(x)d\nu(y)d\omega_1d\omega_2,    \tag{3}
\]
where \(\nu\) is spatial product Haar measure. These are unconditional torus expectations at equal seam strengths. At \(m=2\) each arc consists of one weakened step with its own time links. The common cut slices still have half weight on each arc. The arcs are conditionally independent given \(x,y\).

Fix a set \(E\) of links of one cut. For a bounded real kernel skew in \(x_E,z\), with the complementary coordinates held fixed, set
\[
 (L f)(x)=\int k(x_E,z;x_{E^c}) f(x^{E\gets z})\,d\nu_E(z),
 \quad k(\xi,\zeta;\eta)=-k(\zeta,\xi;\eta).
\]
Here \(x^{E\gets z}\) replaces just those links by \(z\). The operator is bounded by \(\sup|k|\) on \(L^2\) by Cauchy and product probability measure, and skew-adjoint by exchanging the two copies of the selected links. An analogous right operator \(R\) acts on \(y\). Both may be finite sums of such operators. For the pointwise minimization below choose a finite list of fixed bounded kernels. Their associated torus moments are continuous in the parameter by bounded convergence at finite volume.

The trial force for the left operator on arc \(i\) is
\[
       J_{i,s}^{L}=
          \int k(x_E,z;x_{E^c})
            \frac{M_{i,s}(x^{E\gets z},y,\omega_i)}
                 {M_{i,s}(x,y,\omega_i)}\,d\nu_E(z).
 \tag{4}
\]
Use the same rule on the right with the right kernel and the replacement of \(y\). For a list of pairs \((L_j,R_j)\) let \(J_i^j=J_{i,s}^{L_j}+J_{i,s}^{R_j}\), suppressing the parameter \(s\). Define \(J_i^0=-\beta H_i\), where \(H_i\) is the sum of electric plaquette prices at the weakened step on arc \(i\). Each ratio in (4) cancels every unapplied factor. Only the incident mixed plaquettes on that arc and the incident spatial half weights at the cut change. The coefficient in the mixed term is \(s\beta\) when that step is weakened and \(\beta\) otherwise. For one link only one new group element is integrated. The two arcs require separate auxiliary draws if those integrals are represented by Haar expectations. A common draw can change their product expectation.

### 3. What to estimate

Conditional means have simple expressions that we use **only** for the proof. Because both arcs have kernel \(X_s\),
\[
 \mathbb E_s[J_i^0\mid x,y]=X_s'(x,y)/X_s(x,y),\qquad
 \mathbb E_s[J_i^j\mid x,y]=
     \frac{(L_j X_s+X_s R_j^*)(x,y)}{X_s(x,y)} .                    \tag{5}
\]
The right action has the adjoint because its kernel at \((x,y)\) integrates \(X_s(x,z) R_j(y,z)\) with respect to the replaced coordinates. Multiplication by \(n_s(x,y)\) and subtraction of the **unconditional** mean inside the brackets in (5) gives the vectors \(n_s'\) and \(L_j n_s+n_sR_j^*\), respectively. Indeed \(\mathbb E_s J_i^0=\partial_s\log\|X_s\|_2\), and every correction has zero mean by skew-adjointness.

For \(j,k\ge1\) form
\[
  g=\operatorname{Cov}_s(J_1^0,J_2^0),\quad
  d_j=\operatorname{Cov}_s(J_1^0,J_2^j),\quad
  G_{jk}=\operatorname{Cov}_s(J_1^j,J_2^k).
\]
All these numbers are available as ordinary integrals on the torus (3). Conditional independence and the density \(n_s(x,y)^2\) of the cuts make the joint matrix with blocks \(g,d^\top,d,G\) exactly the Gram matrix of the indicated Hilbert–Schmidt vectors. In particular \(G\) is symmetric positive semidefinite, \(d\) lies in its range, and
\[
 \begin{split}
    \|D_s\|_2^2&=g+2c^\top d+c^\top Gc
           &&\text{for }(L_s,R_s)=\sum_j c_j(s)(L_j,R_j),\\
    h(s)&=\min_c\{g+2c^\top d+c^\top Gc\}
               =g-d^\top G^+d\ \ge0,\\
    \int_0^1\sqrt{h(s)}\,ds&\le\arccos(e^{-q/4})
              &&\Longrightarrow\quad K_m\le q .
 \end{split}                                                       \tag{6}
\]
Here \(G^+\) is inverse on the range and zero on the kernel. Any single deterministic continuous choice of \(c(s)\) gives its own upper test using the first line. Using two forces on the **same** arc instead would add conditional noise and would not produce this Gram matrix.

For clarity, (6) needs no continuous choice of pointwise minimizers. For \(\eta>0\) take \(c_\eta=-(G+\eta I)^{-1}d\). These are continuous since the finite-volume integrals and the trial matrices are continuous in \(s\). Their squared speeds lie between \(h(s)\) and \(g(s)\), by comparison to zero in the regularized problem. At each \(s\) they converge to the minimum value in squared speed by diagonalizing \(G\). Dominated convergence gives convergence of lengths. If the limiting length is at most the threshold, the approximating lengths eventually lie below \(\pi/2\). Passing to the limit in \(P_m\ge\cos^4\ell_{L,R}\) proves the implication, including equality. This is an assertion about the population quantities. A fitted matrix from a finite sample need not bound them.

### 4. The Wilson and column tests

The Wilson appendix gives the following distinctions at finite geometry for \(\beta>0\) in the defining \(\mathrm{SU}(2)\) representation.

* A trial acting on just one spatial link with no dependence on other links has \(d=0\) after the gauge projection. This obstruction applies to every linear combination of such trials and uses conjugacy to the inverse in this group.
* Let \(C\) be the sum of normalized real spatial plaquette traces on the left cut and \(P_e\) the operator averaging a single link \(e\) over Haar. Use \(L=[C,P_e]\) with \(C\) acting by multiplication. Its kernel depends on the incident plaquettes and is gauge invariant under simultaneous transformations. At fixed even gaps it gives \(d\ne0\) on a nonempty parameter interval for every positive \(\beta\) except possibly a discrete set. These possible exceptions are zeros of an entire function depending on the geometry and left gap. The zero set may be infinite, but has no finite accumulation point. A zero only makes the leading test inconclusive. For \(a=0\) the left trial has no exceptional set, and for \(b=0\) a right trial has none.
* For each fixed \(\beta>0\) and each even geometry some single-link trial with possibly global dependence on the other links improves the integrated length strictly. The proof supplies a way to search finite polynomial trial lists. It gives no uniform degree bound. For a distinct, explicit full-cut operator see the author observation in `notes/YM-R145br-review-record.md`.

The columns appendix shows that the gain can change an asymptotic verdict. It gives a tunable ferromagnetic two-state transfer with a site field and \(M=(2m)^3\) independent copies. The original rank-one overlap tends to zero. A single rotation coefficient shared by all sites yields a length \(\ell_*\to0\) satisfying
\[
                    \frac{-4\log\cos\ell_*}{K_m}\ \longrightarrow\ 1 .
\]
The argument uses the known two-state singular vectors to certify the performance of the trial list. The criterion itself only needs the correlations in (6).

### 5. Physical order and sources

As in YM-R145, fix a positive integer physical \(L\) before the original ordered mesh–volume filter. Use \(m=L\) times the mesh denominator, the actual bare coupling, and \(B=2m\). A frequent set of regulators with \(\beta\ge0\), even \(m\), and (6) at \(q=1/45\) would yield the four isotropic cost bounds of YM-R56. The order is period index outside and mesh index inside. The period and continuum attachment requirements have not changed. The decomposition into trial fields can vary with the regulator. The target still concerns the full partition.

The background and half-weight conventions were checked in the plan folder with

```sh
sed -n '16,74p' notes/YM-R145-layer-angle.md
sed -n '1,18p' ledger/evidence/YM-R145/moments.md
sed -n '1,24p' notes/YM-R56-original-wilson-seed-to-band.md
```

There are no numerical reductions. The analytic proofs and parameter choices are in the two appendices named above.

## Not done / not checked

**GAP:** A small bound on the integral of the residual \(\sqrt h\) at fixed physical length remains open. In particular the strict improvement in the Wilson appendix may shrink arbitrarily fast with the lattice dimensions. No comparison of the column example to the Yang–Mills running coupling is asserted. No formal certificate or physical spectral conclusion is supplied.

## Resume here

Start with the incident-plaquette trial and the same coefficient at every site of one cut. Use the unreduced cross-arc expectations to bound its performance before attempting to invert a large trial matrix. A separate issue is to control how much a local trial list loses to a full-slice one as the cutoff changes.
