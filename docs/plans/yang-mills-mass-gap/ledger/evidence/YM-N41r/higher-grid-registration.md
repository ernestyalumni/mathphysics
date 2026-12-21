# Physical central grid and conservative CRT precision table

The independently reviewed rounding proof 6bd6d5b32 / 5667fc5f
uses lower-grid rational coefficients through degree 40 or 80.
This deterministic arithmetic extension compares the direct
factorial series (D0c convention) against the previously frozen
local Qwen-assisted, Codex-corrected factored recurrence
qwen_bounds.py. Use beta=11949/5000, n=0,...,80 and terms
k=0,...,48 inclusive, 12,14,16,20 decimal floor grids. For each
of 324 rows predict identical rounded rational values, both
intervals overlap and the true coefficient differs from the
rounded lower grid by at most 2*10^(-digits). Both formulations
and the prior model-assisted recurrence are unchanged by data.
This is a cross-method arithmetic check, not a new completely
independent model review.

For cap2 and cap5, additionally calculate the conservative
D1 one-corner integer clearing bound for three input quaternion
denominators 5 (a fixed prospective rational fixture).
Use the reviewed probability norm bound |moment|<245,
and report the bit length of 2*Q*245 as a conservative number
of primes if every chosen prime exceeds 2^30. This is only a
capacity estimate, not an actual admissible prime list; the
intermediate-map denominator inventory remains mandatory.
Both single and joined rounding errors use the uniform cap-five
bound, even at cap two. Neither error includes the omitted tail.

One CPU nice19/60s/128MiB, exact rational arithmetic, no GPU.
Freeze this script and record all failures before a run.
