# YM-R447r. Independent audit of the four-dimensional twist propagation

## Verdict

An independent Opus 5.5 source review of pin 5b60f814 accepted the transfer formulas, inequalities (1)–(8), and the finite ordinary cube and last-leg applications. It identified an overstated advantage, corrected in the companion note. Standard ordinary transfer positivity and the same rectangular recursion can already avoid a direct contraction at the largest side. The center-resolved construction is an alternative that may use different input information and may be weaker.

The reviewer had the public proof and reference notes only. It did not see the exact lattice data, other reviews, or any downstream proof claim. This note records the PI's comparison and interpretation of its numbered findings.

## Checked steps

1. The six stacks are closed representatives and insert the three commuting center cuts associated with each time choice, also for period one, with repeated incidences counted.
2. The normalized neutral block average and signed Fourier transform have the stated factors of 8 and 64. Dropping electric cuts along successive axes bounds every twisted partition by the ordinary one.
3. Parseval gives the exact magnetic imbalance. Applying R21 to each neutral magnetic block establishes (3), with a sharp aggregate factor when all impurity lies in one block and the squared updated block traces are equal.
4. The charged update (4) bounds a sum of squared sector traces. The untouched update (5) has a real linear contribution from the zero and target indices in its convolution. A two-block rank-one fixture disproves an analogous purely quadratic update.
5. Equation (7) follows from equality of the two mixed differences before taking the bound. The potentially same-level input in the recursion is supplied by an earlier same-axis bound. Real sign on the original directional twisted defect is unnecessary.
6. The last argument in (8), from the final ordinary return, is favorable when omitted. The return at the initial cube costs the factor \((1+R)^{16}\). The ordinary cube total bounds the last ordinary short-leg cost for any axis.

## Baseline limitation

With eight identical magnetic blocks, zero charge and internal purity \(19/20\), the ordinary next-purity estimate is \(721/722\), whereas the aggregate twist estimate is \(357/361\). True magnetic imbalance stays zero, but estimates propagated with a generic magnetic error can give false nonzero caps. With internal purity nearly one and significant charged impurity the upper bounds can instead favor separating flux. Neither behavior supplies physical weak-coupling estimates. R449 uses measured electric sectors directly in the ordinary trace so it avoids the magnetic return, and its input cost can be compared independently.
