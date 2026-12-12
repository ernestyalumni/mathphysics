# YM-R170 | Two pure cubes, signed action and all later rectangles

## Result

The six-percent strip test can be replaced by a comparison of just two **cubes at one coupling**, by a signed integral of their mean total actions, or by a quantitative pressure bound through every larger rectangular geometry. The equivalences use existence of a fixed physical length multiplier before frequency, with changes in that multiplier. In one direction a single strip test gives a bound at every later integer size above an explicit threshold. No aspect ratio or parity restriction enters the rectangular pressure conclusion.

## Labels

**kernel-checked** for the declarations in sections 1–4 at the inputs of section 5. A second isolated replay and independent statement review are requested in YM-R170r. The finite grid argument of YM-R169 is a separate paper calculation. Existence of a hit along the physical scaling trajectory remains open.

## Evidence

### 1. Finite tests in the original variables

Use the compact matrix Gauge and the isotropic Wilson integral of YM-R134L, Realization.lean. All periods are positive integers. Use one \(t\ge0\), product probability Haar and the same shifted action throughout a comparison. Put
\[
 \begin{gathered}
 C_m=(m,m,m,m),\quad B_m=(m,2m,2m,2m),\quad
 g(x)=\log Z_t(x),\quad V(x)=\prod_i x_i,\quad p(x)=g(x)/V(x),\\
 p_\infty=\inf_{k\ge1}p(C_k),\quad D(m)=g(C_m)-m^4p_\infty,\\
 K_m=2g(B_m)-g(C_{2m}),\qquad R(m)=16g(C_m)-g(C_{2m}).
 \end{gathered}
\]
By YM-R168 the infimum is finite and is the pressure limit through all diverging rectangles at this \(t\). Six means \(50 Z_t(B_m)^2\le53 Z_t(C_{2m})\), with \(t\ge0\). In OnlyCubes.lean the two definitions in YM-R157 and YM-R168 agree by definitional equality. For \(t\ge0\) and \(m>0\), the declarations jump_eq, jump_compare and ratio_order give
\[
 \begin{aligned}
 R(m)&=16D(m)-D(2m),\\
 K_m&\le R(m),\qquad D(m)\le R(m)\le16D(m),\\
 Z_t(B_m)^2&\le Z_t(C_m)^{16}.
 \end{aligned}                                                     \tag{1}
\]
Indeed \(D(2m)\le15K_m\) and \(K_m+D(2m)\le16D(m)\) by the preceding pressure bounds. The first comparison in (1) then also gives \(16D(m)=R(m)+D(2m)\le16R(m)\).

Define Cubes by \(t\ge0\) and
\[
               50 Z_t(C_m)^{16}\le53 Z_t(C_{2m}).                 \tag{2}
\]
For every positive \(m\), \(R(m)\le1/20\) implies (2), which implies Six at the **same** \(m\). In the first implication one can use \(e^{1/20}\le20/19\le53/50\). No bulk reference is needed to state either finite premise.

### 2. An all-size conclusion and the converse

Define Tail at \(b\ge1\) by \(t\ge0\) and the following simultaneous condition on every integer \(n\ge b\) and every integer rectangle \(x\) with \(\min_i x_i\ge2n\):
\[
       0\le (2n)^4[p(x)-p_\infty]\le(1/400)^{n/b}.                \tag{3}
\]
The power uses a real exponent. We use Tail only with \(b\ge512\). In particular the prefactor at a very elongated rectangle is the volume of the comparison cube, independent of the length of the longest side.

AllRectangles.lean gives, for \(m\ge512\),
\[
 \begin{aligned}
  {\rm Six}(m)&\ \Longrightarrow\ {\rm Tail}(600m),\\
  {\rm Tail}(m)&\ \Longrightarrow\ {\rm Six}(2m),\\
  {\rm Six}(m)&\ \Longrightarrow\ R(u)\le1/20
                            \quad\text{for every integer }u\ge1200m .
 \end{aligned}                                                     \tag{4}
\]
Here is the argument. Under Six the wide growth bound implies
\[
           \tfrac{1699}{100} K_n\le(1/400)^{n/(600m)}
                \quad(n\ge m).
\]
It uses the initial bound \((1699/100)K_m\le99/100\) and \((99/100)^{600}\le1/400\). The left side of (3) is bounded above by \(D(2n)\) by pressure monotonicity, then by \(15K_n\). Conversely take \(n=m\) and \(x=C_{2m}\) in (3) and use CubeTest and six_of_cube of YM-R168, since \(1/400\le1/320\).

For the last assertion in (4), set \(v=\lfloor u/2\rfloor\ge600m\). The estimates give \(D(2v)\le1/440\). Pressure decreases, and \(2v\le u\le (101/100)2v\). Hence
\[
 R(u)\le16D(u)\le16(101/100)^4D(2v)\le1/20.
\]
This includes odd \(u\). It avoids any inference that \(D(u)\) itself must decrease.

Finite references were checked separately. For any real \(p_*\) write \(A_*(x)=V(x)[p(x)-p_*]\). With \(p_*=p(C_U)\), \(A_*\ge0\) if all sides are at most \(U\), and \(A_*\le0\) if all sides are at least \(U\). At \(t\ge0\), for every \(p_*\), \(b,c,d>0\) and \(0<a\le n\), the scale inequality
\[
       a A_*(n,b,c,d)\le n A_*(a,b,c,d)
\]
requires no comparison of the lengths with \(U\) and no sign hypothesis. See ref_nonneg, ref_nonpos and ref_scale. These statements address the reference signs in YM-R169.

### 3. A single signed integral

Let \(S\) denote the full shifted action without the coupling factor, using the realization of YM-R157. Let \(A_m(z)\) be its mean on \(C_m\) at coupling \(z\). CubeAction.lean proves continuity of the difference, differentiability of the log ratio and the integral identity
\[
        R(m)=\int_0^t\!\left[A_{2m}(z)-16 A_m(z)\right]\,dz.       \tag{5}
\]
The derivative of \(\log Z_z\) is the negative mean action. The integration constant vanishes by normalized Haar at zero. SignedCubes is the test \(t\ge0\) with (5) at most \(1/20\). It involves the **signed total** difference. No pointwise sign or absolute-value estimate for the integrand has been assumed.

### 4. Order of choice

Let \(M_i\) be natural numbers tending to infinity along a filter \(\mathcal F\), and \(\beta_i\) any real schedule. For any of the tests \(P\) let
\[
   {\cal O}(P)\quad\Longleftrightarrow\quad
   \exists L\in\mathbb N,\ L>0,\quad
   \exists^{\rm frequently} i\ \text{along }\mathcal F,\quad P(\beta_i,LM_i).
\]
Eventually.lean proves equivalence of \({\cal O}\) for Six, Cubes, SignedCubes, Tail and the signed strip test Net of YM-R157. The implications change \(L\) by a fixed positive integer before frequency. The size restriction in (4) holds eventually. For Tail the entire simultaneous family (3) holds inside a hit at its single \(\beta_i\). The pressure reference can depend on \(\beta_i\). The result neither selects a new multiplier at each index nor asserts a hit for every index.

### 5. Replay

The combined evidence consists of the YM-R168 baseline, the five additional YM-R157 modules Price through RawRate and the four YM-R170 files above. Use the registered task and ledger/evidence/YM-R170/reference.md and release.md. Stage the public October input at 3456e5e75cf8d4cd558955a5c7638fba2d68f464 with the YM-R134L stage script. Pass the combined evidence and fresh stage read-only to YM-R170/check.sh in the isolated offline Lean 4.35.0 mathlib image. Pass those directories and the log to YM-R170/verify.py.

The initial compilation at b7ba4d8b reached the final module but the verifier rejected the source digests. Each of the four original digest strings was for the development bytes without a final line feed. A byte audit during preparation of independent reading tasks found this discrepancy. The corrected freeze a79f90d3 kept every Lean byte, changed the four digest strings in the verifier and release table and required a new build. The earlier run is excluded.

The fresh investigator compilation at the corrected freeze produced 46 modules and 178 axiom reports. The 29 shared modules and the two five- and eight-module extensions reconstruct the YM-R157 and YM-R168 transcripts, with original footers, at SHA-256 692200f1ee59a0c3b57a1b4c4880c307a093c0f5d8b2452acf023d226af5c847 and 6fbd24ea6f65c31a3eb353fb17103277adc49494ae56f9c244437968d222f8f9 respectively. Each of the 28 new reports lists exactly propext, Classical.choice and Quot.sound. The 272-line lean-audit.txt has SHA-256 cbbcc1432fbe865c1a629fd78280400479ca22270cc7419b01308f39fb12f970. All six registered alterations were rejected separately. These controls test the transcript checker. Compiling the sources is essential.

## Not done / not checked

GAP: none of (1)–(5) supplies the first small Wilson cost at physical scaling. Pressure convergence for each coupling alone gives no estimate of (3) as the coupling varies. No statement here proves a continuum theory, a physical mass gap or uniqueness.

## Resume here

Look for a bound on the finite difference (5) or the two positive integrals in (2) in which the extensive term cancels before estimating the error. Preserve the order of length choice and frequency.
