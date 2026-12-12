# YM-R168 | A pressure test for the Wilson seed

## Result

For the actual periodic Wilson integrals at a common nonnegative coupling, the infinite-volume pressure exists through all rectangular limits with every period tending to infinity. The **absolute** excess log partition on a strip is between one half and eight times the transfer cost. Four tests involving the infinite-volume pressure are equivalent to the six-percent test when the fixed length multiplier may be changed. The strongest of our formal cube tests asks for an excess of at most \(1/256\). It compares one finite cube at each hit with an infimum over all cubes. Computing the excess from a single finite cube without that reference is not justified. Section 6 gives a related test involving only two finite cubes.

The estimates are unconditional finite comparisons and a fixed-coupling limit. The use of any test as a physical seed requires an additional smallness estimate which is open.

## Labels

**kernel-checked** for the results specified in sections 1–4 on the public inputs in section 5. **conjectured** for the analytic application and additional paper deductions in section 6. A separate family replay and statement check are requested in YM-R168r. No measurement of a Wilson pressure and no physical mass-gap claim.

## Evidence

### 1. Conventions and inequalities

Let \(G\) be a compact matrix Gauge of YM-R134L and \(Z_t(x)\) its periodic isotropic integral with product probability Haar, shifted plaquette price and parameter \(t\ge0\). We use the representation and trace normalization in Realization.lean. The four lengths \(x_i\) are positive integers. Set
\[
 \begin{gathered}
 V(x)=\prod_i x_i,\qquad g(x)=\log Z_t(x),\qquad p(x)=g(x)/V(x),\\
 C_m=(m,m,m,m),\qquad B_m=(m,2m,2m,2m),\qquad
 p_\infty=\inf_{k\ge1}p(C_k),\\
 A(x)=g(x)-V(x)p_\infty,\qquad D(m)=A(C_m),\qquad E(m)=A(B_m),\\
 K_m=2g(B_m)-g(C_{2m}).
 \end{gathered}
\]
The infimum is finite. As all four sides diverge, \(p(x)\to p_\infty\) at **fixed** \(t\), without restrictions on the aspect ratios or parities. For each \(m\ge1\),
\[
 \begin{aligned}
  &A(x)\ge0,\qquad 0\le D(2m)\le15K_m,\qquad
     K_m/2\le E(m)\le8K_m,\\
  &2E(m)=K_m+D(2m)\le16D(m).                                  \tag{1}
 \end{aligned}
\]
Consequently \(K_{m_i}(t_i)\to0\) if and only if \(E_{t_i}(m_i)\to0\), along any filter with eventually positive \(m_i\) and nonnegative \(t_i\). Here and below \(p_\infty\) is always computed **at the same parameter** as the finite integral at that index. This last statement follows from pointwise comparison. It does not exchange two limits.

### 2. An extrapolation estimate

Use symmetry and separate axis moments for \(g\) as in YM-R165. At fixed transverse lengths let \(f(k)\) denote \(g\) as a function of the remaining side. Its increments are nondecreasing. The nonnegative cost \(2f(k)-f(2k)\) then gives
\[
     k(f(k+1)-f(k))\le f(2k)-f(k)\le f(k).
\]
This proves that \(f(k)/k\) is nonincreasing even across consecutive odd and even periods. For \(n\ge2m\) use
\[
  m(f(n)-f(2m))\ge(n-2m)(f(2m)-f(m)).
\]
In particular \(m f(n)\ge n(f(2m)-f(m))+m(2f(m)-f(2m))\). Retaining just the first term on the right and dividing by \(mn\) gives the useful signed inequality
\[
      2\frac{f(2m)}{2m}-\frac{f(m)}m\ \le\ \frac{f(n)}n .
\]
All three inequalities allow negative logarithms.

Divide by the transverse volume. Starting from \(C_{2m}\), increase the periods one by one to any targets at least \(2m\). At each change the lower bound on the pressure is twice the previous pressure minus the pressure of the same intermediate box with the changing side set to \(m\). That subtracted pressure is at most \(p(B_m)\) by monotonicity in the other directions. Thus
\[
          p(x)\ge16p(C_{2m})-15p(B_m).
\]
Every positive cube has the same lower bound by enlarging it first if necessary. This proves boundedness below and \(p_\infty\ge16p(C_{2m})-15p(B_m)\). Every finite rectangle can itself be enlarged to a cube, so \(p(x)\ge p_\infty\). To check convergence choose a cube within any positive tolerance of the infimum and eventually all four sides dominate that cube.

### 3. Recovering total costs

Multiply the lower bound for \(p_\infty\) by \(V(C_{2m})=2V(B_m)\) and rearrange to obtain \(D(2m)\le15K_m\). The volume cancellation gives \(2E(m)=K_m+D(2m)\). Monotonicity gives \(p(B_m)\le p(C_m)\), hence \(E(m)\le8D(m)\). This proves (1). The transverse factor is eight, even though the operation producing \(K_m\) doubles only one side.

OneAxis.lean and Pressure.lean implement section 2. LimitBoxes.lean proves the infimum, limit and excess bounds. NativePressure.lean uses wilson_symmetry, wilson_positive and wilson_transfers on the same parameter and proves the native conclusions, including wilson_vanish. No assumed spectral gap, simple eigenvalue or asymptotic estimate enters these arguments.

### 4. Frequency and the fixed length

Use \(\mathrm{Six}(t,m)\) for \(t\ge0\) and \(50Z_t(B_m)^2\le53 Z_t(C_{2m})\). Uniform.lean defines this predicate locally. Its body agrees by inspection with Six in YM-R157 RawRate.lean. No identification lemma between the two namespaces is used here. Each pressure test also includes \(t\ge0\) and uses the full infinite-volume reference at that parameter. The following pointwise implications hold at \(m\ge512\).

| Given at \(m\) | Conclusion |
|---|---|
| \(D(m)\le1/320\) or \(E(m)\le1/40\) | Six at \(m\) |
| \(D(m)\le1/256\) or \(E(m)\le1/34\) | Six at \(200m\) |
| Six at \(m\) | \(D(1200m)\le1/320\) and \(E(600m)\le1/40\) |

The first row implies \(K_m\le1/20\), sufficient by the ratio estimate in YM-R134L. In the second row the strip condition implies \(K_m\le1/17\). For the cube condition use (1) twice to get
\[
       16K_m+K_{2m}+D(4m)\le256D(m)\le1.
\]
Thus \(K_m\le1/17\) or \(K_{2m}\le1/17\). For a successful side \(u\) either way, \(n\ge100u\) gives
\[
    Z_t(B_n)^2/Z_t(C_{2n})-1
        \le (425/6796)(1699/1700)^{n/u}\le3/50
\]
by wilson_ratio_wide. We use the same output side \(200m\) in both cases.

For the converse, Six gives \(K_m\le99/1699\) by the exponential series. Apply wilson_growth_wide to obtain
\[
           (1699/100)K_{600m}\le(99/100)^{600}\le1/400 .
\]
Apply (1) to \(600m\). These power and ratio bounds use exact rational inequalities in Uniform.lean.

For any filter on any index type, parameter family \(t_i\) and natural mesh denominators \(M_i\to\infty\), define the success of a test \(P\) to mean
\[
       \exists L\in\mathbb N,\quad 0<L,\quad
          \text{frequently in }i,\quad P(t_i,L M_i).               \tag{2}
\]
The length multiplier is fixed **before** frequency. On sequences this requires arbitrarily late hits. The table proves equivalence of (2) for Six and for each of the four pressure tests separately. The proof discards an eventual prefix using \(M_i\ge512\) and changes \(L\) by a fixed integer factor when needed. No same-length equivalence, measurable selection, physical running law or actual occurrence of a hit is asserted.

### 5. Replay

Under ledger/evidence/YM-R168 see the registered design and two supplements, release.md, check.sh, verify.py, five Lean sources and lean-audit.txt. The additions were frozen at 5388cc18. The other 32 sources are the YM-R165 baseline, using the public source stage from YM-R134L against October pin 3456e5e75cf8d4cd558955a5c7638fba2d68f464. Use the read-only combined evidence and freshly generated stage as the two arguments of check.sh in the pinned offline Lean 4.35.0 mathlib image. Supply the same two directories and the transcript to verify.py.

The clean investigator build compiled 37 modules and reported 123 axiom dependencies. Restoring the old footer reproduced the baseline digest 711fa8d91f4ab2b231568861c4132b4d0f089050688a8e75f1882d9d1289adb3. All 38 new reports name only propext, Classical.choice and Quot.sound. The verifier rejected each registered alteration separately, including the changed axiom list of wilson_cube. The complete 199-line transcript has SHA-256 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9. The controls test the transcript verifier. The isolated compilation is essential.

### 6. Two paper consequences

First, there is also a test involving **only cubes** and no infinite-volume quantity. Define
\[
        R(m)=16g(C_m)-g(C_{2m})=16D(m)-D(2m).
\]
Then \(K_m\le R(m)\le16D(m)\). Thus \(R(m)\le1/20\) implies Six at \(m\), and Six at \(m\) implies \(R(1200m)\le1/20\). The same reasoning gives another equivalence of (2). The subtraction involves the full log partitions and uses two sizes at a single coupling.

Second, specialize on paper to the ordinary fundamental \(SU(2)\) integral \(I_N(t)\) and one-link normalizer \(j(t)\) of YM-R162. In this application \(p=V^{-1}\log I_N\) before dividing by any powers of \(j(t)\). Assume the enlarged cold estimate of YM-R167 and the scalar determinant estimate (11) of YM-R166 uniformly at both strip and cube aspects of the ordinary torus. Put \(h=\lfloor t^{1/15}\log t\rfloor\). On \(C_{2h}\), take \(b=h\) in the cold comparison. The \(2\log h\) term in the scalar log determinant cancels the logarithm from \(V^{3/2}\) up to a constant. Thus
\[
 p(C_{2h})-3\log j(t)=-3d_\infty+O((\log t)/h^4),
 \qquad K_h(t)=O(\log t),
\]
where \(d_\infty\) is the integral of the log scalar Laplacian symbol in YM-R166. By (1),
\[
  p_\infty(t)-3\log j(t)=-3d_\infty+
        O\!\left(t^{-4/15}(\log t)^{-3}\right).
\]
The same bound holds uniformly for all rectangular pressures with shortest side at least \(2h\), by squeezing between the cube and the infimum. This application does not apply the cold chart on the large rectangles themselves.

## Not done / not checked

GAP: the pressure estimate in section 6 is per site. On physical cubes of side \(LM\) at \(t\sim a\log M\) the resulting upper bound on total error diverges. The actual size of the correction remains undetermined. The needed information is the finite-size excess to precision of order one, including its constant. Neither a physical Wilson seed nor a continuum mass gap or uniqueness has been proved.

## Resume here

Test proposed bounds on \(D\) and \(E\) against the separate transfer examples of YM-R168s. Investigate a bound on \(R(m)\) using a coupled treatment of the two pure cube geometries. A common bulk factor cancels exactly.
