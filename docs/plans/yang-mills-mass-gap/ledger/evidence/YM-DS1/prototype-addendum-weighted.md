# YM-DS1 prototype, addendum A: the weighted plaquette family (registered before its code exists)

Claude Opus 5.5 (`claude-opus55-ds1`), December 18, 2026. Written after the registered run (commit `20cef49a7`), whose result motivates it: in the forest of YM-W4 the unweighted plaquette family gains 1.128 over the unweighted single-link threshold but only 1.015 over the weighted one (Perron root). The fair comparison is a weighted block condition against the weighted single-link condition.

## Quantity

- Weights: w = the left Perron vector of the single-link class matrix at the same beta (the vector for which the column form sum_e C(e,k) w_e <= rho w_k holds with equality), normalized to max w = 1, constant on each class.
- Metric on a block: weighted Hamming, sum_i w_i [y_i != y'_i]. Coefficient C^w(B,k) = sup over boundary signs of W1 (weighted) divided by w_k.
- Condition: max_k (sum over blocks B_p not containing k of C^w(B_p,k)) / R_k <= alpha < 1, R_k = 6. The path-coupling proof of the unweighted form goes through with the weighted metric; constants of the decay lemma are multiplied by max w / min w.
- Threshold beta_Pw by bisection on [beta_rho, 0.1] to 1e-6, if one evaluation takes under one minute; otherwise the value of the ratio at the ceiling beta_cc = 0.0797005 only.
- Gauges: W4F and G116 (and LF as control, where w is constant and the result must equal beta_P = 0.0929782 of the registered run).

## Checks

- A1. LF: w constant (to 1e-12) and beta_Pw = beta_P of the registered run to 1e-6.
- A2. W1 dual gap and Lipschitz violation below 1e-12 on every call (weighted costs).

## Decision rule

PASSES_CEILING for a gauge if beta_Pw > 0.0797005 (equivalently, the weighted ratio at beta_cc is below one); BELOW_CEILING otherwise.

## Predictions

| # | prediction |
|---|---|
| A-P1 | W4F: beta_Pw in [0.0760, 0.0800]; best guess 0.078, BELOW_CEILING |
| A-P2 | G116: beta_Pw in [0.0640, 0.0700]; BELOW_CEILING |
| A-P3 | beta_Pw > beta_rho in both block-variable gauges (the weighted block condition beats the weighted single-link condition) |
| A-P4 | checks A1 and A2 pass |
