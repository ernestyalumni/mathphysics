# YM-R428c K5. Independent Opus audit of the fixed-mesh thermal crossover

## Result

A fresh Opus 5.5 session audited the exact K5 source b56856e8 and conditionally accepted the thermal law, band masses and best retained rank law. The review requested clarifications to the fixed-side thresholds, complex bounds and wording. It identified no proof step requiring a new derivation in K5 under the pinned hypotheses. This is an audit of the derived fixed-mesh result. The independent status of the underlying K3/K4 inputs is a separate question.

## Labels

**Source-claims** for the cross-family referee verdict. A separate Codex read-only derivation reproduced the upper and lower counting logic. No arithmetic experiment or formal replay accompanied this review.

## Evidence

The blinded report pins K1 at 101f71bf, K3a at 92d59987, K3b at 4ea6a8a2, K4a at a461b895, and K4b at 799e8240. The review report digest is SHA-256 4ceab548e3ba520b1075ee6302b355fa9b0e1c32af28e2387f9a826a3c6b38a0. The report checked the per-edge drift estimate, support fusion, maximum well-separated packing, circuit decorations, square-contact and long-circuit counts, arbitrary real spectral powers, the complex band inverse, the logarithm of the annular determinant, the mean estimate, and the exact rank and thermal quantifiers. No outside claim follows from using a second model family.

The referee identified an explicit false variant of the packing objective. Place three vertex-disjoint squares centered along a row, with each outer square conflicting with the middle one and the outer two nonconflicting. There are no individually good squares, whereas the maximum packing has size two. Removing the middle square turns both outer ones into individually good squares in one face step. Their count has jumped by two, violating the one-step estimate. The true maximum packing has not increased. This checks a concrete point where the upper-bound argument needs the maximum rather than the individually good count.

The exact first-band correction in YM-R439 independently gives nontrivial thermal weight when \(p u^2\) tends to a finite positive constant in the Hamiltonian normalization. This answers the referee's question about the scale \(|\xi|^2\log N\) and does not supply a full higher-band law outside K5.

Clarifications are recorded by the author separately at 2609cd03. They include even \(L\ge4\) for the local packing assertion, even \(L\ge6\) for the long-word grouping, eventual even \(L\ge4j+2\) for the \(j\)-th band, the half-plane bound on the complex drift for horizontal contours, real Wilson spectral powers versus integer-period path integrals, and the small-coupling domain of the comparative weights. The thermal family describes a smooth crossover. Langelage, Münster and Philipsen (2008), arXiv:0805.1163, §3.1, equations (29)–(30), supply the earlier strong-coupling glueball-gas comparison cited in K5.

## Not done / not checked

GAP: Neither the fixed spatial regulator nor the restricted relationship between coupling and period has been removed. The review authorizes further work within the pinned conditions. It does not establish any Wilson isotropic weak-coupling bound or physical continuum mass gap.
