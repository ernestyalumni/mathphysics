# YM-R145r | What the two-layer criteria require of the boundaries

## Result

Opus 5.5 and Kimi K3.1 Pro accepted the finite angle, moment and replica calculations. This record answers the requested qualifications.
The uncorrected angle test implies the signed test, with strict separation already for two independent spin chains.
Both uncorrected rank-one tests force each freely evolved boundary to have large overlap with the leading eigenvector. Small physical cost alone does not imply these overlaps in general transfer families.
Use the same even gaps and the zero-strength marginal laws for the moment correction. The physical estimates are open.

## Labels

**source-claims** for the reports of the independent readers. **conjectured** for the paper calculations and the additional control examples. This is an author response. The new examples are analytic statements on matrices, with no numerical experiment or implication for a Yang–Mills continuum limit.

## Evidence

### 1. What was reviewed

Each reader received the following original files. The SHA-256 digests were checked before the response in the plan folder with `sha256sum notes/YM-R145-layer-angle.md ledger/evidence/YM-R145/{moments,replicas}.md`.

| Original file | SHA-256 |
|---|---|
| `notes/YM-R145-layer-angle.md` | `a120c2d3b5397929e4352aac76cc4e8f82f4ae925f0b2254d1a0ce7af60cb074` |
| `ledger/evidence/YM-R145/moments.md` | `4872501a8a0111cf7f52006003d746c7ea9addc9524fea7fa2acdd9958000fb7` |
| `ledger/evidence/YM-R145/replicas.md` | `ea8aaabcdbcc769f1519a6bbf4e238ac7c20520a93a9bbbfc3d448658855ec06` |

The Opus 5.5 response has SHA-256 `f69df782c66af9b31b7581771ffd5b2931ece04ad19529eed625ed4ea473abe2`. The Kimi K3.1 Pro response has SHA-256 `b3b58904b55e8046f11d408b26b0670e8e0246104835b03a2d98b9a314bf6c88`. Both reports are held separately. These were independent paper readings without tool execution. Each checked the \(m=2\) edge case, noncommuting factors, normalization and sign of the mixed derivative, rank thresholds and example, cut marginals and paired-copy gluing. Neither reading included the subsequent rotations in YM-R145b.

### 2. Which test is stronger?

Opus requested the explicit ordering \(K_m\le2F\le-4\log\cos\ell\) for \(\ell<\pi/2\), now in the main manuscript. For the **unrotated** rank-one test, the signed integral \(F\) inherits every pass of the angle test. It uses the first moments in equation (6), whereas \(\ell\) uses a diagonal family of connected correlations. Comparing the thresholds alone does not determine which integrals are easier to bound rigorously.

Here is strict separation at \(q=1/45\). For \(m=2\) take two independent copies of the positive two-state matrix in §5 of the main note. For one copy the normalized path follows a great-circle arc of angle \(\theta=\arctan(\tanh(\gamma/2))\). For the tensor square the overlap is \(\cos^2\theta\) and the length is \(\sqrt2\,\theta\), since derivatives on distinct unit factors are orthogonal. Choose \(\theta=\arccos(e^{-q/8})\in(0,\pi/4)\), realized by \(\gamma>0\). Then \(F=q/2\). But
\[
                       \cos(\sqrt2\,\theta)<\cos^2\theta .
\]
Indeed \(2\log\cos\theta-\log\cos(\sqrt2\,\theta)\) vanishes at zero and has positive derivative on this interval by strict convexity of the tangent on positive angles. Thus (5) fails for that same target.

### 3. Boundary alignment and a failure of both tests

Write \(n_0=u\otimes v\) with unit vectors, and let \(\psi_1\) be a unit leading eigenvector of \(n_1=T^{m/2}/\sqrt{Z_m}\). By Cauchy and the spectral decomposition,
\[
 r^2\le\|n_1u\|^2
       \le|\langle u,\psi_1\rangle|^2+p_2(1-|\langle u,\psi_1\rangle|^2).
\]
The same holds for \(v\). Thus either raw test at target \(q\) requires
\[
    1-|\langle u,\psi_1\rangle|^2,\quad
    1-|\langle v,\psi_1\rangle|^2\ \le\ \frac{1-e^{-q/2}}{1-p_2}.
\]
Take \(p_2=0\) in rank one.

Opus supplied a two-state obstruction. At \(m=2\) take \(w=(1,1)^\top\) and
\[
              T_s=\begin{pmatrix}e^{-sL}&e^{-sL}\\e^{-sL}&1\end{pmatrix},
              \qquad L>0 .
\]
Its determinant \(e^{-sL}(1-e^{-sL})\) is nonnegative, the kernel entries positive and the weights exponential in \(s\). In the limit \(L\to\infty\) the final operator approaches projection onto the second coordinate. Thus \(K_2\to0\), while \(r\to1/2\), \(2F\to4\log2\) and \(\liminf\ell\ge\pi/3\). Both uncorrected tests fail eventually at the stated target. This example is an abstract transfer, with a nonzero electric price on one diagonal. The analytic example in `ledger/evidence/YM-R145b/columns.md` has zero electric diagonal and a positive site field.

### 4. Other changes and rejected shortcuts

* **Gauge averaging.** Kimi suggested treating each fixed temporal-link configuration as positive semidefinite. In the defining \(\mathrm{SU}(2)\) representation fix the time links at the two endpoints of one edge to \(J=\operatorname{diag}(i,-i)\) and \(I\), respectively. Take the two spatial link values on this edge to be \(J\) and \(I\), keeping all other spatial values equal between the slices. The mixed word on this edge is \(I\) in one order and \(-I\) in the reverse order. The other mixed words agree in both orders and the spatial endpoint product is symmetric. Thus at positive electric coupling the fixed-link kernel is not even symmetric. We retain positivity via the double gauge average.
* **End strength and numerical error.** The revised manuscript states the exact zeros of \(c(0,t)\) and \(c(s,0)\) and the sharper integrated midpoint error. This controls discretization only. The two proofs of the trace and angle bounds use operator positivity of \(T\). No positivity of the intermediate crossed kernel is assumed.
* **Cut moments.** For each pair of trial lists, \(F\) and the moment matrix must have identical even gaps, even when the most balanced gaps are odd. Orthonormalization is under the zero-zero marginals. Kimi's warning about an unnormalized list is direct. For two independent fair signs at \(n_0=n_1\), using \((1,1+x)\) and \((1,1+y)\) gives an all-ones moment matrix, whose putative multiplier would be 16 at unit purity. Those lists violate orthonormality. The moment \(c\) in the valid one-pair bound changes the upper cost by \(\log(1+c^4)\). To recover a specified excess \(b\ge0\) from this term alone one needs \(|c|\ge(e^b-1)^{1/4}\). Arbitrarily small gains can matter right at a threshold.
* **Binary bound.** In the \(D\)-state example at the binary threshold, \(\cos^4\ell+\sin^4\ell/(D-1)<e^{-q}\) for \(D>2\) and \(0<q<\log2\). Thus the improved threshold is false without the rank restriction. Its small-\(q\) effect is now quantified by series in the main note.
* **Physical order.** The main note cites YM-R56 and the original filter description. The axis relabeling uses isotropy of the action at a common coupling and leaves the short and transverse lengths distinct.

## Not done / not checked

No signed integral, endpoint moment or corrected angle is shown to satisfy a uniform physical bound. The abstract examples do not establish a lower bound on the physical trajectory. The referee assessments do not formally verify the original or revised proofs.
