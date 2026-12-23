# YM-K31A evidence registration

- **Date:** 2026-12-23
- **Lane:** uniform escape from bad boundary configurations
- **Type:** analytic derivation and explicit finite countermodel; no numerical run
- **Base:** `68731f9f9`
- **Research note:** `notes/YM-K31A-conditional-minorization.md`
- **Sources:** `YM-R552rareqb-good-pin-return.md`, `YM-R552starc-codex-green-limit.md`

## Acceptance rule

Accept only the displayed Haar-decomposition, coupling, and two-state algebra after checking all
normalizations and quantifiers. Reject any inference from marginal good-pin probability or
conditional refresh to worst-bad-pin escape, and any inference to native SU(2), volume-uniform
`R_T<1`, or continuum mass gap without additional hypotheses.

## Predictions and checks

The countermodel predicts, before any implementation is written, uniform `pi_X`, good-pin mass
`(1+epsilon)/2`, coverage `(epsilon,1)`, centered eigenvalue
`(1-epsilon)/(1+epsilon)`, return gap `2epsilon/(1+epsilon)`, and zero bad-pin Haar minorant.
These are exact algebraic identities, not sampled outputs.

## Reduction status

The coordinator checked the normalization, densities, eigenvalue, gap, and overlap algebra. No
computational artifacts were generated. Independent adversarial and cross-family review remain
required before the program relies on the packet. No native Wilson estimate was measured or
claimed.
