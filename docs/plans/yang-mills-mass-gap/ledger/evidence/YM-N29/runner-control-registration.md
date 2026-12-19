# N29A indexed runner synthetic control

Register before invoking the case runner. These are artificial
all-unit-dimension scalar networks and do not use the N29 physical
intertwiner tables. They isolate the case bookkeeping, reference
comparison, response assembly and failure gates.

For each of the registered two primes and REAL mode encode the
following artificial complete groups, by putting the desired scalar
into the first vertex factor and setting all remaining factors
and x-edge weights equal to one. Always use nx=2, all twelve edge
dimensions one and the normalized scalar value as supplied.

- J=0, p=1 and p=2, unit-weight mode. Electric Z=1; the three
  representative lag-zero marked values are 1/4. The three
  p=2 lag-one entries are structural zeros, with no files.
  Expect R_1=11/4, R_2=11/2 and the matched purity derivative zero.
- J=1, p=2, unit-weight mode. Electric Z=868. Include all eleven
  individual faces at both lags. The values for the end-plane,
  middle-plane and side representatives at lag zero are
  (1/2,3/4,1); at lag one they are (1/8,1/4,3/8).
  All members of each face orbit receive its value.
  Expect R_2=53/2. These marked values are artificial,
  not an assertion about actual spin-network amplitudes.

Total expected manifest entries 102, including nine structural
zeros and 93 actual executed scalar inputs. Supply an independent
exact synthetic reference list computed from these prescribed
values. Verify every case and all eighteen full-orbit records for
the J=1 fixture, as well as the nine response sums and three J=0
purity derivatives. The reference for each modular value is its
rational residue.

Then use separate REAL-only J=1 full-face synthetic copies:
first change the plane2 lag-one value and its independent
reference to 1/2 (all other values fixed), so per-case comparisons
still pass but the combined symmetry gate fails. Second omit
that face-lag row entirely in both index and reference; the
mandatory full-face coverage gate must fail. A final one-case
synthetic reference mismatch at J=0 Z must fail at the
individual comparison gate before response aggregation.

Run the frozen host-only reader and indexed runner on one
low-priority CPU after a fresh resource claim. No GPU, actual
gauge fixture, or archived data is used. Any source change
after a failed synthetic control is recorded at a new pin.
