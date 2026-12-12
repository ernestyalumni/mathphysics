# YM-R347r | Bent-path smearing and a maximum norm obstruction

## Result

The two readings support the claimed maximum norm chart range under the earlier Wilson inputs. The separate one-link obstruction concerns that chart alone.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R347 at `e5f357f9`. The local follow-up at `869e05d1` was checked separately here. No measurement or formal replay.

## Evidence

For offsets \(1\le u,v\le D=\lceil R^{1/3}\rceil\), each long run has weight \(D^{-2}\) and lies on disjoint links from the other long runs. The connectors cost \(O(D)\) after convexity, giving gradient square \(O(D+r/D^2)\). The Hessian Hilbert–Schmidt norm costs \(O(R)\). The amended shifted-trace lemma keeps both charges through the Gaussian Jensen step. All shifts have the same pair of exceptional sites. A closing transverse run is split first to keep the forward and reverse connector variables distinct within each path.

The ordered interval argument survives a reversed edge because conjugation preserves the Euclidean Gaussian and intertwines the smooth link extension. The exceptional list includes all placements and straight pieces. At a scale \(R\), \(R^3\delta^3\le 2c_A^2\delta R^2/b\), so the per-length weights \(R^{-1/3}+R/b\) are summable through the refinements. Rounding the grid can create repeated nodes. After dropping them every positive parent and child gap has a uniform lower bound times the nominal mesh. The heat continuation uses the exponent \(7/6>1\).

For the converse select a positive density of links sharing no face, conditional on the others. Each selected variable has a one-link Wilson density. Escaping a prescribed small ball has a probability bounded below by a constant times \(\exp(-Ct/b^2)\), uniformly in the center, by centering the cap at the mode and integrating a disjoint annulus of width comparable to the natural scale. The chart forces all face chords into such balls. Conditional independence on the selected set yields (4).

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R347 | Kimi K3.1 Pro | 5c6c62574abf76cf0c0d5a136be47a39f559e5472a42bb1352b4c8d9713bf474 | 6e9e1c2d565d9e5e32859366b95b0ac17d221a92e67349518f605cb86a50a80a |
| R347 | Opus 5.5 | 5c6c62574abf76cf0c0d5a136be47a39f559e5472a42bb1352b4c8d9713bf474 | 0190ab96bb7dce275f6cdcc6be48bc06e1fa0a2af93365ac89cf0ae7543a8f36 |

## Not done / not checked

GAP: No conclusion for a domain with averaged link size follows from this maximum obstruction. The bound is not an estimate for a conditional Wilson law with prescribed exterior.

## Resume here

Use averaged norms before applying any maximum over sites. Track which coverage probability is needed by a pressure or by an insertion.
