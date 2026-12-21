# Original offline answer

Qwen3.8 9B Distill Q8_0, standalone offline completion, greedy,
seed 565, 4096 context, 1500 output token ceiling, 180 seconds.
The prompt of 23dda05c4 used a single user turn and empty thinking
prefix. Generation exited zero in about 32 seconds. Raw stdout
SHA-256 is 0c26e1a8b1765f9d9e29b52868de6bd6fb12732589372a547dd2a9ccf6053316.
Source is lines 3–68 verbatim through the final Python token, excluding
the runner's trailing end marker. Source SHA-256 is
3361ec001bea0972e70102162713ee528fe6133d017340b819514b16b1e03028.

Unreviewed candidate. Both definitions are present and safe for
the bounded synthetic attempt. Pre-execution inspection predicts
failure of the negative even midpoint and empty product. The code
also references an unimported math module, unpacks tuples incorrectly
and does not implement field arithmetic for the product. Keep the
original registered tests and record their outcome without fixes.
