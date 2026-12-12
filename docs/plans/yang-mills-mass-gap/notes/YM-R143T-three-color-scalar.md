# YM-R143T. Real comparison for the three-color test

## Result

Lean checks two separate real inequalities from `YM-R143-two-arc-three-colors.md`. The ordinary second-moment bound gives \(w\le\sqrt{7R/12}\). The smaller second-moment bound from the paper projection gives \(w<39/50\) over the stated range \(1\le R\le53/50\). The first proof is independent of the projection calculation. The second result sharpens the uniform endpoint cap over this interval. For some individual \(R\), including \(R=1\), the first expression is already smaller than \(39/50\).

## Labels

**Kernel-checked.** The real implications `YMR143T.unprojected` and `YMR143T.three_color`, with their input lists below. **Conjectured** for the upstream paper identification of those inputs with finite Wilson expectations. The independent scalar calculation checks the numerical optimization, including the join and the strict endpoint.

## Evidence

### Interface

The variables are real \(R,S,A,u,w\). The hypotheses common to both inequalities are
\[
  1\le R\le53/50,\quad 0\le u\le1,\quad 0\le A\le Ru,
  \qquad S\le u\sqrt{(R-1)/6}.
\]
Each theorem assumes
\[
          w\le S+\sqrt{R/6}\,(1-u)\sqrt{C(A)}.
\]
The two functions in `ledger/evidence/YM-R143T/Three.lean` are
\[
 \begin{aligned}
  \text{full}(t)&=(7+9t)/2,\\
  \text{projected}(t)&=[7+9t-\max(1-3\sqrt t,0)^2]/2 .
 \end{aligned}
\]
The definition `bracket R u C` uses \(C\) as a **value**, giving \(u\sqrt{R-1}+(1-u)\sqrt C\). The function of a moment argument is evaluated before passing that value into the bracket.

In the paper \(R=X^2/Y\), where \(X=Z_\beta(m,2m,2m,2m)\) is the partition function of a rectangular torus and \(Y=Z_\beta(2m,2m,2m,2m)\) is that of the long cube. The rectangle trace \(w=W(2m,m)\) is evaluated on the long cube. \(S\) is the mean scalar overlap averaged over the six oriented windings. \(A,u\) are the long and short expectations of the squared modulus of a normalized winding trace. The bound on \(S\) uses only the upper side of the paper estimate on \(|S|\). The premise \(0\le A\) is present in the signatures and unused in the two proofs. It records the interpretation as a moment. Both formulas on real numbers use Lean's total square root.

The two choices of \(C\) correspond to different estimates in the paper. The full norm bound uses the expected squared Hilbert–Schmidt norm of the average of two conjugations on the traceless complex matrices. The smaller norm bound uses the rank of the test, a pointwise singular-value argument and then a moment estimate. Both are **inputs** to this formal calculation.

An independent source review accepted the two real implications subject to the replay and identified the following boundaries.

| Formal input | Paper step |
|---|---|
| \(1\le R\le53/50\) | The positive difference of the two laws has mass \(R-1\). The upper cutoff is the six-percent assumption. |
| \(0\le u\le1,\ 0\le A\le Ru\) | Unitarity bounds the normalized trace. Testing the positive difference measure with the lower-slice squared modulus gives the upper bound on \(A\). |
| \(S\le u\sqrt{(R-1)/6}\) | The six distinct characters and scalar comparison are (2) and (3) in the paper. |
| `hw` with `full` | Equation (4), the twelve real overlaps in (5), and \(\mathbf E t^2=A\) for \(t=|\operatorname{tr}U_0|/3\) by exchange of time and space on the long cube. |
| `hw` with `projected` | The same steps, followed by the codimension-two loss and the Jensen estimate in section 4 of the paper. |

In particular, \(\mathbf E t^2=A\) is part of the justification of `hw`, and no random variable \(t\) occurs in the real theorem. The edge \(u=1\) needs no division by \(1-u\). Either arc comparison then gives \(w\le S\le\sqrt{(R-1)/6}\le1/10\) directly.

### Checked steps

1. `decreasing` compares the full bracket at \(0\le v\le u\le1\). Set \(g(u)=\sqrt{(7+9Ru)/2}\). By comparing squares, the proof gives \(g(v)\ge7/4\) and \(g(u)\le g(v)+3(u-v)/2\). Together with \(\sqrt{R-1}\le1/4\) this bounds the bracket by its value at \(v\). With \(v=0\), `unprojected` yields \(\sqrt{7R/12}\).
2. `projected_mono` and `small_projected` justify the substitution \(A\le Ru\) and the branch \(Ru\le1/9\) where \(C(Ru)=3+3\sqrt{Ru}\). For \(Ru>1/9\), `joined` uses the decreasing full bracket at \(v=1/(9R)\). Its cost there equals \(3+3(1/3)\).
3. For \(x\ge0\), `tangent` verifies the upper bound \(K+Lx\) on \(\sqrt{3+3x}\) by exhibiting the square remainder \(5(x-1/5)^2/8\), with \(K=11\sqrt{10}/20,\ L=\sqrt{10}/4\). In `near_bound`, \(x^2=Ru\) gives \(37u/25\ge74x^2/53\). The proof completes a square to get
\[
 K+Lx-\frac{37}{25}u
 \ \le\ K+\frac{53}{296}L^2
 \ <\ \frac{1852}{1000}.
\]
This covers the small branch and the join. Finally `three_color` uses \((53/300)(1852/1000)^2<(39/50)^2\).

### Replay

Use the approved offline Lean 4.35.0 image. Mount the directory `ledger/evidence/YM-R143T` read-only and set `EVIDENCE` to its absolute path in the container. The driver creates a fresh temporary directory, runs one low-priority thread and verifies the object file and all eight reports.

```sh
sh "$EVIDENCE/check.sh" "$EVIDENCE"
```

The clean transcript records Lean commit `eb6cafb7290e8bd5f2937522d8d804f58f02bafc`, four explicit signatures and eight axiom reports. Only `propext`, `Classical.choice` and `Quot.sound` occur in those lists. The SHA-256 of `lean-audit.txt` is `fa79bdbc7956fc96ac764fd3fa3a30c0228125ac59299cdeae7945f911cff720`. The SHA-256 of `SHA256SUMS`, covering the source, driver and transcript, is `909696efc336475f89fc2e7d8862b7281c4e8400b1991cb05e1c742748f6525e`.

## Not done / not checked

There is no formal construction of the two measures, no proof of the six center characters or their complex Gram cancellations, no computation of the rotation spectrum, and no proof of the projection or Jensen steps from the physical fields here. The separate charged-transfer comparison is needed before converting the trace cap to a bound on the mean plaquette price. These implications supply no strip upper bound, scaling trajectory or physical mass gap.

## Resume here

Run `sha256sum -c SHA256SUMS` from the packet evidence directory to check the supplied files. Compare each printed theorem against the corresponding paper assumption before and after projecting. The distinction between the two choices of \(C\) matters even though the domains and the scalar-overlap premise are the same.
