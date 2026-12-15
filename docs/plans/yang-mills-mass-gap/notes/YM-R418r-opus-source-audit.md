# YM-R418r. Independent source review of the one-site SU(2) enclosure

## Result

A fresh Opus 5.5 session reviewed the submitted YM-R418 proof and main rational reducer. Its verdict was **accept with minor changes**. It found the upper and lower purity inequalities valid, including the bound on the infinite electric tail and the upper bound on the true vacuum eigenvalue. The requests concern the explanation of retained-sector diagonality, the two magnetic polynomial enclosures, and the controls for sector inventory and independent input files.

## Labels

**Reproduced by independent source review** for the operator reductions and rational bounding rules, with the corrections below. The reviewer did not run either program or audit the subsequent hand-bound supplement. It did not independently verify the printed intervals. A separate independent calculation, reported by YM-R418, supplies the 49 exact Haar moments.

## Evidence

1. The product \(W^{1/2}DW^{1/2}\) and \(D^{1/2}WD^{1/2}\) have the same nonzero eigenvalues. The angular momentum multiplicities count the three integer spins and their triangle condition, and give 15 retained physical states in the stated parity pattern.
2. Per-link center symmetry removes cross-mask couplings. Within a mask, independent scalar-coordinate sign symmetry distinguishes the retained states. Permutations of the links preserve \(C\) and probability Haar, so permutations of a retained state reuse the same moment table.
3. Degrees 5 and 6 give respectively lower and upper polynomials for **both** \(W\) and \(W^2\). The rational moment implementation's packed degree fields hold the maximal single-coordinate degree \(14\), below the field capacity \(16\).
4. The electric factor bound follows term by term in the Bessel series. The finite and exterior spin sums are disjoint. For every sector the omitted diagonal block is below \(D_{\rm hi}\) in the operator order, so eigenvalue-wise min–max gives the needed second trace. The leakage must be counted twice. The two-block form bound includes arbitrary vacuum admixture into the omitted block.
5. The purity lower bound uses retained fourth moments and an upper full second moment. The upper bound uses a lower excited weight and the monotone scalar purity upper function. The rational comparisons and directed display of decimals use the right inequality signs.
6. The original inventory guard compared against a fixed list. It can derive the expected dimensions from the same invariant multiplicity rule and thereby expose a mismatch between the implementation's retained basis and the spin inventory. The moment comparison should reject the same file passed twice. Independent provenance still depends on the separate oracle and separate command, not the filename check.

The author recorded the submitted source and follow-up pins on tracker item 651. The independent part of this review is the derivation and source audit. No archived numerical output was opened by that reviewer.

## Not done / not checked

The reviewer did not execute the independent moment oracle, the main reducer, or the negative controls. The scope remains a single one-site spatial torus with an anisotropic coupling choice. No original physical seed or continuum result follows.
