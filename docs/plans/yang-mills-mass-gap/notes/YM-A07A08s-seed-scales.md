# YM-A07A08s | One Wilson seed at three starting scales

## Result

A single conditional bound on a periodic Wilson rectangle can supply the numerical seed used by both the native-period and vortex arguments.
In particular the six-percent ratio bound at integer side $b\ge512$ suffices for the $1/80$ log-cost bound at $160b$ with the **same** bare coupling.
The R118 bounds then apply on a specified grid, and a separate transverse symmetry gives the A06 extension.
The older A07 estimate can also be inserted in the R48 row selection on paper, even when the native period has no dyadic form.

## Labels

**Conjectured.** These are conditional paper compositions across separate source packets. The archived declarations below document the ingredients. No new kernel replay or machine-checked composition is claimed. **Reproduced** refers only to the source comparisons and arithmetic in the companion statement audit.

## Evidence

Use the positive rectangular, isotropic, periodic Wilson integral $Z$ at fixed bare $\beta\ge0$ and write
$$
 K_b=2\log Z(b,2b,2b,2b)-\log Z(2b,2b,2b,2b).
$$
All references below are to mathphysics under the Yang–Mills plan, with evidence modules under `ledger/evidence/YM-`. Unqualified sources are from `9509291e`. The immutable Git **directory** objects for the additional evidence are listed below so the inputs can be compared without relying on branch names.

| Module | Source directory object |
|---|---|
| A06 | `376f79b81e6937ba84df63720079c041b1392153` |
| A10 | `ea0de987cad4428cb02d5911b72da255c845bedd` |
| A10r | `a432dad574c75c470b9778690e4c28bb664e714b` |
| R134L | `5dab6efbb70a40a0430e85533a79ac0e6f8b4b3d` |
| R134S | `79b64c6c899285229d11ad0de28def2bff7e5a2c` |

Read each cited file with `git show "$tree:$file" | nl -ba` for an additional module, or `nl -ba "$file"` for a checked-out one. The symbols below refer to the displayed formulas, independent of elaborator namespaces.

### 1. Getting the stricter numerical seed

The real integral in `R56/WilsonRecursion.lean:10–16,32–35` is the real part of `R55/AxisEnergy.lean:65–68`. Both `A10/WilsonAttachment.lean:19–22,39–46` and `R134L/Realization.lean:20–27` use those dimensions on positive rectangles. Thus $K_b$ is the axis-zero `shortCost` of `R56/BoxRules.lean:151–157` and the `p1` of `R112/SeedAllWidths.lean:42` at this box. Isotropy gives the same bound in all four orientations, by `R57/IsotropicBox.lean:71–72`. In particular $K_b\ge0$ by the common positive transfer at $\beta\ge0$.

* If $K_b\le1/45$ at any integer $b>0$, A07 `Regulator.lean:135–161` and `MixedBox.lean:123–130` give $K_{32b}\le(44/45)^{32}/44<1/80$. Indeed $(45/44)^{32}\ge1+32/44+496/44^2=240/121>20/11$.
* Under the same bound with $b\ge128$, `R134L/Realization.lean:85–89` gives the shorter choice $K_{2b}\le17K_b^2\le17/2025<1/80$.
* Suppose instead $b\ge512$ and
  $$
  50Z(b,2b,2b,2b)^2\le53Z(2b,2b,2b,2b).
  $$
  By `R134S/RawWilson.lean:19–35`, $K_b\le\log(53/50)<99/1699<1/17$. Apply `R134L/Realization.lean:120–124` with $n=160b$. This gives
  $$
    K_{160b}\le\frac{100}{1699}\left(\frac{1699}{100} K_b\right)^{160}
       <\frac{100}{1699}(99/100)^{160}
       <\frac{100}{1699}e^{-8/5}<\frac1{80}.
  $$
  For the last comparison, $\exp(8/5)>\sum_{j=0}^4 (8/5)^j/j!=9067/1875>8000/1699$. The multiplier 160 is sufficient. No optimality is asserted.

Each conclusion is pointwise in the regulator and changes the starting length. A frequent antecedent on a filter gives a frequent conclusion on that filter if the required size constraint holds eventually. For $b=LM$ with $L>0$ fixed and $M\to\infty$, the last conclusion starts at physical length $160L$. No change in the coupling, measure, selection order or native period has been made.

### 2. Vortex implications on finite boxes

Take SU(2) and $\beta>0$. Use `A10r/FiniteCheck.lean:15–48` for $Z,V$, the two positive-box logs $F,F^v$ and $\rho=(Z-V)/(Z+V)$, all three output functions extended by zero on degenerate boxes. The theorem `both_inputs` supplies exactly `YMR112W.Hyp` and `YMR118.Hyp`. Choose any of the starting sides $t$ obtained above, or supply $K_t\le1/80$ directly.

Write $n_k=2^{k+3}t$, $w_k=2^{2k+5}t$ and $R_k=100^{-4^k}/3$. Then
$$
  \rho(n_k,2n_k,2^it,2^jt)\le R_k\qquad(1\le i,j\le2k+6).
$$
Indeed `A06/PropFive.lean:14–18` gives the width and doubling identities. In `A06/FromSeed.lean:48–51,164–175`, `c1_from_seed` gives the $1/200$ plane costs and `c23_from_seed` gives the two $R_k^2$ transverse bounds at the next plane. The latter covers both spectators through $2k+8$, so restrict the third-direction estimate to $2k+6$ and keep the full fourth-direction range. These are the inputs of `R118/WideTori.lean:234,487–496`, `all_widths`. This use of A06 does not require a transverse swap for $V$.

For arbitrary $i,j\ge1$, `A06/FromSeed.lean:188–217`, `proposition_five`, has a further hypothesis. It needs $F^v(n,2n,a,b')=F^v(n,2n,b',a)$ for every $n$ and $a,b'>0$. The swap in `A10/FieldVortex.lean:116–136` exchanges the **marked** axes. For the required swap take $\sigma=(2\,3)$, keeping the two marked axes 0 and 1 fixed. Pull the integral back by `rotation_integral` at lines 89–110. The ordinary energy is unchanged by `R57/IsotropicBox.lean:48–69`. By lines 10–12 and 31–34 the vertex bijection preserves the tests $x_0=x_1=0$ and carries each marked loop to the corresponding loop with the same ordered directions 0 and 1. Reindexing the sum in `A10/FieldVortex.lean:28–32` proves invariance of the correction. If $n=0$, both lifted values are zero. This supplies the further hypothesis on paper, giving
$$
 (F-F^v)(n_k,2n_k,2^it,2^jt)
 \le \max\{1,2^it/(2w_k)\}\max\{1,2^jt/(2w_k)\}\frac{51}{25}R_k .
$$
These are auxiliary rectangles at the same regulator. Their sizes do not assert anything about which torus is returned by a continuum construction.

### 3. Where the A07 estimate enters R48

This is a separate implication for the original positive transfer and source hypotheses of `R48/SelectedRows.lean:37–43`. Retain `C.Makes`, the ordered symmetric smooth selected table, a finite list of past tests, the actual `order.fuse` and fixed positive physical integer $L$. Suppose `R56/WilsonSeedBand.lean:11–15`, `SeedAtScale`, at $b=LM$. The larger scales in section 1 can also supply this premise with $L$ changed correspondingly.

1. Fix $d,k$ with $d<k$, the reflected controls and constants as in `R44/Simultaneous.lean:27–39` and `R48/SelectedRows.lean:46–52`. For $0<\varepsilon\le1$, intersect the frequent **good regulators** with those eventual source tests, the period room $P>2(k+2L+d)$, and the additional eventual bound $P\ge8\cdot2^c L$ where $9z_{h+1}^2/16<\varepsilon$ for all $h\ge c$, $z_j=(44/45)^{2^j}$. See `R38/Nested.lean:11–15` and `A07/Geometry.lean:11,36,78`. Select a regulator there. This keeps the coupling sign and seed on the witness. Neither is in the output record of `frequent_native_rows` alone. Put $N=PM$. The bracket $4\cdot2^h b\le N<8\cdot2^h b$ has $h\ge c$.
2. The ordinary transfers on all boxes follow from `R54/GraphTrace.lean:82–89` and `R56/WilsonRecursion.lean:35–44`, or the staged `A10/WilsonAttachment.lean:72–81`. For the **nominated** strip, use R48's own matrix `sampledHeat` from `R46/NativeError.lean:15`. The common unrestricted-time limit and positivity are `R37/Rectangular.lean:50–65`. For every integer $t>0$ its real trace limit is the real part of `stripPartition` at side $t$ in the chosen axis $a$. This is $Z(t,N,N,N)$ by `R55/AxisOriginal.lean:26–28`, `R55/AxisEnergy.lean:65–68` and the swap $0\leftrightarrow a$ of `rotated_box`. It gives the `AxisQuadrature` required by `A07/NativeRows.lean:38–43`. No equality of two separately chosen mesh families is needed.
3. Intersect this eventual margin with the source tests on the same quadrature index. Use $c_{\rm norm}=1/\lambda_{\max}$ in `R46/NativeError.lean:25–32,42–51`. The diagonal and tail agree by `R42/TraceWords.lean:12`, `R43/FiniteMargin.lean:11` and `A07/NativeMargin.lean:25`. In `R48/SelectedRows.lean:54–80` this replaces the use of the exact dyadic period, the old ratio test and the old tail estimate by a single tail $<\varepsilon$ and the same bound $w_i^{LM}\le44/45$ off the top. Evenness still holds since `OpenAI-YM-20261028@3456e5e75cf8d4cd558955a5c7638fba2d68f464:YM/Lattice/Scale.lean:28–34,67–76` gives $4\mid N$. The half-length and room arguments at lines 81–111 therefore still apply at shifts $0,2LM$. They give the two squared errors bounded by $\varepsilon$ times the same fixed constants. The first and pair approximations come from the simultaneous tests.
4. This supplies the row fields at $q=44/45$ required by `R48/Rows.lean:12–32` for each tolerance, without constructing a single diagonal regulator sequence. The conclusion for that list is the centered quadratic-form inequality, with multiplier $q^2$ at shift $2L$. Applying this particular R48 substitution at $160L$ would change the shift to $320L$. The distinct R134S result at the original length uses its own source hypotheses.

## Not done / not checked

**GAP:** No seed along an actual trajectory, selected source hypotheses, identification across full releases, positive field strength, reconstructed spectrum or physical mass gap has been supplied. The grid estimate and the native row estimate are separate consequences of common input. Neither follows here from the other. The paper arguments require independent review and a compatible joint build before any new kernel claim.

## Resume here

Check the fixed-stack transverse swap, the growth constants, and the exact row witness in separate small declarations. Preserve the different starting lengths and every outer and inner filter when composing them.
