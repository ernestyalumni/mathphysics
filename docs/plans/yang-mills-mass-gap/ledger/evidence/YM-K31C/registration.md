# YM-K31C evidence registration

- **Date:** 2026-12-23
- **Lane:** independent exact controls and certificate requirements
- **Type:** exact analytic controls and rational arithmetic; no numerical run
- **Base:** `87b579ab3`
- **Research note:** `notes/YM-K31C-exact-controls.md`
- **Sources:** `YM-W2-layer-strong-coupling.md`, `YM-N41F11-complete-connected-corner.md`

## Acceptance rule and predictions

Before any implementation is written, require the beta-zero self-update to agree pathwise, the
one-plaquette `A=I` versus `A=-I` fundamental response to have difference
`2 lambda+O(lambda^2)`, and the displayed reversible chain to have centered `L^2` and row-TV
contraction exactly `1/2`. Require missing-face and negative-coefficient mutations to make a
joined-row verifier reject.

For the final N41F11 arithmetic, conditional on its reported inputs, require
`120/241<1/2`, `120/361<1/3`, and `(3/2)(120/361)<1/2`. These checks do not validate the
acquisition of `e_join` or any operator input.

## Reduction status

The coordinator checked the Haar first-order expansion, the two-state eigenvalue and row TV, and
all displayed rational identities. No modular acquisition, chart cover, tail estimate, or joined
row was independently regenerated. No numerical artifacts were produced.

## Adversarial review of frozen commit `e6eb29482`

Lane D returned **ACCEPT**. It independently checked the Haar/character selection rules, both
response controls, the reversible-chain constants, and every rational inequality. The successor
commit makes explicit that `h(e)=e/(1-3e+e^2)` is increasing on the admitted interval, so the
endpoint diameter calculation applies for every `e_join<5/24`. This remains an analytic-control
note, not an N41F11 audit receipt. Independent cross-family reduction remains mandatory before
reliance on N41F11 or a future certificate.
