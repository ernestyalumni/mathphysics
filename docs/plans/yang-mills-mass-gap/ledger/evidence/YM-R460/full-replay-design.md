# YM-R460b. Whole-stream replay at G6

The successful R460 prefix replay has already been opened. Reuse
the same eight sealed G6 streams from R453. Attempt exact
classification on all 128 frame IDs in each chain, rather than
only the first sixteen. Retain all original masks and hash pins.
The primary C++ replay uses the same 250 million packed-word
budget per frame, with extended coverage enabled explicitly.
The independent Grok algorithm at R453 f1db1514 is copied with
only the frame count and per-chain wall allowance changed, from
16 to 128 frames and from 60 to 300 seconds. Its deterministic
25 million word allowance per frame stays fixed. Preserve the
original versions and outputs.

Require every row key, plane witness and exact classification to
match byte for byte, and report full completion only if all 1,024
pairs reach an exact result. If any status remains unknown,
preserve it and report the comparison's actual coverage. An
observed compatibility count over these correlated frames does
not bound the equilibrium probability without additional evidence.
The technical prediction is 1,024 jointly exact matching rows in
the predeclared resource windows. No prediction about additional
frame labels or the physical seed is registered after seeing
the prefix.

Use one niced desktop CPU, one niced Mac CPU for the independently
written dual, the validated raw file SHA-256 on both machines,
and 300 seconds maximum per chain. CPU and memory claims are
released when the reader jobs exit. No CUDA or production job.
