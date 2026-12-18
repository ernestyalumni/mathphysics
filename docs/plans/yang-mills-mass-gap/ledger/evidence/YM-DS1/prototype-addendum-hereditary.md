# YM-DS1 prototype, addendum B: the hereditary (truncated) plaquette family (registered before its code exists)

Claude Opus 5.5 (`claude-opus55-ds1`), December 18, 2026. Written after addendum A (outputs committed at `50d7045c1`). The decay lemma that (L) needs (note, E3, Proposition 1) requires the condition for blocks truncated by frozen links, DS_h, and truncated coefficients are not bounded by whole-block coefficients in general. Addendum A computed whole blocks only. This addendum tests whether its headline (the weighted plaquette family passes the Z2 class ceiling in the YM-W4 forest) survives truncation.

## Quantity

- For a plaquette block B_p (its free links) and a nonempty subset Q of B_p (the links of B_p not frozen), the truncated block law on Q is mu(y) proportional to exp(beta (s prod_{i in Q} y_i + sum_{i in Q} h_i y_i)), with s = +1 if Q = B_p (the fixed links of F are +1) and s in {+1, -1} free if Q is a proper subset (the frozen links of B_p carry arbitrary values). The fields h_i are as in the registered run (a plaquette other than p meets B_p in one link).
- Hereditary coefficient: C^h(B_p, k) = max over Q and s of the sup over boundary fields of W1 (weighted Hamming with the weights of addendum A) divided by w_k.
- Condition: max_k (sum over blocks B_p not containing k of C^h(B_p,k)) / 6 <= alpha < 1. Since the frozen pattern of each block is maximized separately, this is sufficient for every frozen set P (conservative), and it is at least the whole-block ratio of addendum A.
- Evaluations: W4F weighted at beta_cc = 0.0797005 and at beta_Pw(W4F) = 0.0829946; LF unweighted at its beta_P = 0.0929782; if one W4F evaluation takes under two minutes, the threshold beta_Ph(W4F) by bisection on [0.0700, 0.0830] to 1e-5.
- Check B1: with Q restricted to Q = B_p the program must reproduce addendum A's ratio at beta_cc (0.957622) to 1e-6.

## Decision rule

PASSES_CEILING_HEREDITARY if the W4F weighted hereditary ratio at beta_cc is below one; BELOW otherwise.

## Predictions

| # | prediction |
|---|---|
| B-P1 | W4F weighted hereditary ratio at beta_cc in [0.95, 1.02]; best guess 0.975, PASSES_CEILING_HEREDITARY |
| B-P2 | the maximizing subsets are pairs (two-link truncations), not single links |
| B-P3 | LF unweighted hereditary ratio at beta_P = 0.0929782 in [1.00, 1.05] |
| B-P4 | if computed, beta_Ph(W4F) in [0.0790, 0.0830] |
| B-P5 | check B1 passes; W1 dual checks pass |
