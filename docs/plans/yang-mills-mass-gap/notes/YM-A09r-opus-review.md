# YM-A09r | Center-paired Wilson traces and the A08 interface

## Result

Two independent Opus 5.5 sessions examined the Codex paper argument. The first accepted A09 equations (2), (4) and (5) and withheld a verdict on the missing interface definitions. The second received the definitions and accepted the paper interface subject to clarifications. This note records both reports in edited form, with a correction to one optional suggestion. **Accept the finite paper statement as amended**, including the hypotheses of A08 at fixed \(\beta>0\). This does not establish a lower bound uniform in a physical scaling limit.

## Labels

Independent paper review. The coordinator checked the source statements and supplied the edits. The transfer attachment itself was not run through Lean in this review.

## Evidence

The two sessions received the public argument and definition excerpts only. Response SHA-256 digests, in order, are
`00ddbee4fdd1fc785e597fa14081a186f509ab32aef07992211f61497868870a` and `7cae982e0f968bdc647dc0e2565134cb82593786e2367f88f5ad936eb8f1af3d`.

### Independent reconstruction

The normalized kernel contributes \(e^{-\beta(1-\tau)}\) per plaquette. The central sign in the last mixed layer changes only the selected axis-2 links. Two parallel signs in a spatial plaquette cancel even when the link labels coincide. The mixed closing plaquette sees one sign even when \(L_2=1\). At \(t=1\) one integrates \(K(X,cX)\) on one copy. Changing the closing orientation in the paired sum uses invariance of the sampling weights under the label involution. The identity on the transverse axes uses the very same twisted action in the endpoint half-weights, leaving their mixed factors untwisted.

On the one-site box the six faces are commutators. For independent Haar \(U_1,U_2\), averaging conjugation by \(U_1\) yields \(\int \tau([U_1,U_2])\,dU_1=|\operatorname{Tr}U_2|^2/4\). Thus the linear term in \((Z-V)/2\) is \(\beta/4\). In (5), \(c_\beta=1+O(\beta^2)\), \(\rho=\beta/4+O(\beta^2)\), \(|E|=3\) and \(\int g^2 h^{-2}=1+O(\beta)\), so the bound has the same linear term. For general positive lengths gauge averaging leaves the character of the straight loop invariant. Its convolution factor is \(\rho^{L_2}\), including a single self-link. The odd trial vector has eventually positive norm and a strictly positive limiting quotient. The largest odd eigenvalue dominates the quotient. Raising nonnegative quantities to the fixed integer power \(t\) and summing the odd powers gives the stated direction.

### Interface and repairs

1. If two cell labels share a point, the old preimage-of-point formula could double-count mass. Assign masses by preimage of the **label**. Use the fair sign and the label of the flipped sample to couple to the doubled array. The amended argument includes a finite cover construction, treats zero weights, and uses the chordal metric. The mesh property transfers from any compatible compact metric by uniform continuity.
2. A07 requires one chosen finite positive matrix sequence for every positive time on the given transverse box. A08 requires that very sequence for the paired limit. The doubled labels have a fixed enumeration at each order, and the sign exchange gives the required involution and matrix symmetry. Repeated or unused tags do not obstruct diagonal square-root weighting. No predetermined mesh is required by either record.
3. The second report also suggested a proof on a product with a fair sign. Its suggested tiles and tags need adjustment. If the kernel there is \(K(c^sX,c^{s'}Y)\) and tags are \((x_a,s)\), choose cells by \(\ell_q(X)=a\) at sign \(s\). Using \(\ell_q(c^sX)\) instead need not put \(X\) near \(x_a\). The amended A09 uses the direct coupling throughout.
4. The periodic and twisted integrals define a single pair of box functions. Each cut represents those functions. The transverse conditions require only existence of the corresponding quadratures. The swap exchanges indices 0 and 1. The additive logarithmic normalization is proportional to volume, hence cancels under \(2f(l)-f(2l)\). This last check uses the actual R118 definition.

From the plan directory, the central interface checks are reproducible by reading the following excerpts.

```sh
sed -n '19,29p' ledger/evidence/YM-A07/Regulator.lean
sed -n '48,70p' ledger/evidence/YM-A08/PairedKernel.lean
sed -n '12,15p' ledger/evidence/YM-A08/AxisCost.lean
sed -n '20,24p;76p' ledger/evidence/YM-A08/ZeroFaces.lean
sed -n '55,60p' ledger/evidence/YM-R118/WideTori.lean
```

## Not done / not checked

The extra R112 attachment sentence is outside the accepted scope. The two sessions did not run a Lean build. Formal instantiation of the physical expressions is a separate task. Strict positivity of a flux sector provides neither the full-purity seed nor the claimed continuum gap.
