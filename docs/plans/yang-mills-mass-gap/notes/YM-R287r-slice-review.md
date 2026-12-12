# YM-R287r | Information from two stochastic readings of one spatial field

## Result

Both readers recover the two-threshold test, the bound uniform in the transfer trace and the asymptotic bound. The conditional mean estimate raises the finite margin to 1/360 of a nat. Neither requirement has been proved for the tuned Wilson sequence.

## Labels

**conjectured**. Paper audit. YM-R287 at 8b3a8b23 read by two other families. Strengthened margin and stated heat hypotheses at 98ea6eb5. The transfers and heat constants enter through YM-R264r and YM-R280r. No measurement or formal replay.

## Evidence

The variable at each end is the spatial gauge orbit at a fixed Euclidean slice. The intervening semigroup acts on the full equilibrium ring with generator normalized by \(\int|df|^2d\mu\). Its heat at positive time has a smooth density. The product metric and Wilson law are invariant under site rotations, reflection at the chosen slice and Euclidean translations. The feature at that slice belongs to the invariant even subspace, and translation may be performed in the full heat before restricting. The conditional law of the full field given the orbit is invariant under the stabilizing symmetries. None of these statements replaces the full heat by a Markov semigroup on spatial slices.

The feature is nonnegative with unit norm. For its centered version the heat pairing is \(U(s)\) and the squared norm is \(v\). The binary randomization in (4) has mean \(b+U(s)\) on the joint law and \(b\) on the product. This is a relative entropy lower bound. In the other direction the integrated log of the diagonal after compressing the heat gives an upper bound on the information via the full state at half time. An estimate on a scalar probe alone cannot give the required information upper bound.

For a second lower bound, let \(a(X_s)\) be the conditional mean of the centered initial feature given the final observation. Its pointwise length is at most \(\sqrt2\) times the conditional total variation distance to equilibrium because the diameter is at most \(\sqrt2\). The event version of the binary estimate gives \(I_{\rm slice}(s)\ge\mathbb E\|a(X_s)\|^2\). Pairing with the centered feature at the final time costs at most the square root of \(v\) times this second norm. Thus \(I_{\rm slice}(s)\ge U(s)^2/v\) when \(v>0\). Under the two premises on pressure and failed trace, \(U(s_*)>v/3\), \(v>19/40\). This gives \(19/360\), exceeding \(1/20\) by \(1/360\). The update uses an estimate already present in the reviewed proof.

For the trace ratio, \(z\le K_m\le z+1/25\) under the pressure premise. The difference \((28/9)(1-e^{-z})^2-z-1/25\) is increasing up to \(\log2\) starting at \(\log(40/21)\) and concave from there to \(5/2\). Its two outer endpoint tests are strict. At larger \(z\) the Bernoulli estimate is at least \(z/3-h_2(1/3)\). For the asymptotic form, the loss coefficient is \(L_\tau=(4+252\tau/25)\delta\), so a growing stochastic-time multiplier requires the specified joint limit. The condition \(L_\tau\le1/2\) is itself a pressure restriction. At \(D_h=1/50,\tau=1\) it is not available. The sharper resolvent comparison in YM-R280 is essential to the finite constants.

The alternative mechanisms are distinct. With a nearly frozen excited eigenvalue the pressure change can be very small despite a large trace. With many weak modes a spread spectrum can have a sizable pressure change and the row-motion argument need not apply. Neither example rules out the Wilson estimates.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R287 | Kimi K3.1 Pro | afe068f594bcbb10877e4fc886af0aa0b372b7cf201f45c8b4c382992b66cce0 | 7009fbd496b7a65cb1c64ff3f69e57d96a4e3155001a50e9398280e2d1d02bdd |
| R287 | Opus 5.5 | afe068f594bcbb10877e4fc886af0aa0b372b7cf201f45c8b4c382992b66cce0 | dd5db796ce62a7e34aaf3a1473d2e98042e3fce1596d5c914808609ae1bf92aa |

## Not done / not checked

GAP: No proof of the simultaneous pressure and information estimates at fixed physical multiplier. No physical gap, uniqueness or construction follows from this review.

## Resume here

Seek a bound on the stochastic information that uses the actual spatial conditional law. Keep the two readings at the same Euclidean slice.
