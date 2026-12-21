# Third D0c coefficient arithmetic control

Before any physical-coefficient D0c acquisition, reuse the frozen
local Qwen-assisted, Codex-corrected positive recurrence in
qwen_bounds.py (b26975863) without modification. The new adapter
independently rounds the factored series lower endpoints, with
a conservative geometric remainder based on the first omitted
ratio. Input x=11949/10000, n=0,...,8, terms k=0,...,48,
grid 10^20, c0=1. Require interval width < 10^-20 and
0 <= true c - rounded c < 2*10^-20. Primary 088015385 and
independent 5f9df76be compute their own coefficients. The
rounded rationals of all nine rows must agree exactly. Raw
interval endpoints may differ because our positive tail bound
is coarser. No moment contraction or full-spin sign is
independently validated by this arithmetic-only control.

One niced CPU, 60 seconds, 128 MiB address cap. Retain
failures and report exact results. No model rerun is needed.
