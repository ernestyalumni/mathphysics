# YM-R536. Nondegenerate held-out Wilson bridge

The original A temporal recipe places unit weights on some links and
therefore can erase a cycle parity exactly. Keep the A and B packets
fixed. Use a separate held-out fixture C, equal to A except that in
every nondefective temporal slab the edge ratios are
\(2+((t+e)\bmod2)\). The defective temporal slabs 12 and 13 keep
all edge ratios 1024. All spatial weights, periods, completions, and
windows are identical to A. Positive temporal contrasts on every edge
give strictly positive Fourier eigenvalues of each parity kernel.

## Decisions

- Run both existing exact algorithms with a separate selector and
  compare the full canonical ledgers under fixture name `C`.
- Apply the A gates to C. In addition, each good-window coefficient
  must lie strictly between zero and 1/4, and the paired bridge
  diameter must lie strictly between zero and the two-arc envelope.
- Require strictly positive fixed-terminal and fixed-initial diameters.
  Require the forward product of the two good-window coefficients
  to be strictly smaller than either, and the sum of the forward and
  reverse products to be below 1/4. These gates make both positive
  dependence and a nontrivial two-arc bound observable.
- Keep the defective coefficient one and verify TV > 1/2 for the
  same opposing endpoints in its short bridge. The two closures must
  continue to perturb the unconditioned endpoint law while preserving
  every fixed-endpoint mark conditional.

Freeze this additions-only protocol and the selectors before running C.
Use one niced desktop CPU for under 120 seconds and 128 MiB. C repeats
the two independently formulated exact algorithms. The model-derived
comparison, if available, remains scoped to A and B.
