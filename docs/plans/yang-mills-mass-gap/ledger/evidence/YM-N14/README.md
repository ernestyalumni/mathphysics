# Evidence for the design of YM-N14

Note: [notes/YM-N14-zero-flux-lower-sum-design.md](../../../notes/YM-N14-zero-flux-lower-sum-design.md). No Monte Carlo data. Both scripts are pencil-level and run in seconds.

| File | Content |
|---|---|
| `band_model.py`, `band_model.report.txt` | the one-band model of YM-N06 recomputed (its four exploratory values are reproduced), the cell H6 with the free lattice and the continuum dispersion, the share of the sum by momentum shell, a spin-two band at a guessed mass |
| `ritz_lower_sum_check.py`, `ritz_lower_sum_check.report.txt` | exact linear algebra on 2,000 random instances: energies from generalized eigenvalues are upper bounds, the resulting sum is a lower bound for the excited trace, and $F$ of it a lower bound for the cost; no violation |

    python3 band_model.py
    uv run --with numpy python3 ritz_lower_sum_check.py
