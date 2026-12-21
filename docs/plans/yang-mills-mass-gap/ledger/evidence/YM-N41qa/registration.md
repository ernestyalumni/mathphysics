# YM-N41qa generic arithmetic QA

Use one offline local Qwen 9B Q8 generation, at most 1,500 output
tokens and 180 seconds. Supply only the generic text in `prompt.txt`.
Retain the raw response locally. Extract the Python source verbatim,
excluding only non-code wrappers. Inspect before any execution.
Commit the unmodified core in a second freeze before running checks.
If the source is unsafe or incomplete, record failure without running.
No silent retries or repairs.

The two independent synthetic controls in `check.py` are fixed in
advance. Enumerate centered representatives including negative and
even ties, supply shifted residues, check larger signed integers and
invalid inputs. Form rational pair sums with Fraction and determine
modular residues by exhaustive search in small prime fields. Include
zero, negative, exact and modular cancellation, repeated indices,
reversed input, sparse large indices and invalid denominators.
I predict exact agreement and all expected rejections.
Any discrepancy, exception or resource limit fails the original core.
Record the initial outcome before considering any separate repair.

Run `python3 -I -B check.py` under one low-priority CPU with a
30-second and 256 MiB bound after source freeze and a fresh claim.
These are arithmetic controls only. No project data, physical inputs,
matrix schemas from a research run, or hosted inference. Neither
success nor failure establishes an independent physical reduction.
