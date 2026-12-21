# Independent D0d cap-one signed cover and replay registration

**Status.** Conjectured (paper derivation), with a frozen exact verifier and prospective synthetic controls. The physical cover has not been run by this reviewer. Scope is the coefficient tuple of D0c, the physical cap-one moments, and the single-corner targets. A full-spin tail, both directions of the joined-graph criterion, and cutoff-uniform estimates require separate evidence.

**Inputs.** Use the 594 rational invariant coefficient entries from the schema at `f788d90cd` only after the two contraction readers agree, the held-out and orientation controls pass, and the PI records the digest of the exact coefficient CSV. Supply that digest independently of the input file. The verifier checks the digest, exact exponent order, all six moment keys, every denominator, the row count, and the 84 forced mean zeros. The D0d geometry and perturbation assumptions are pinned at `f0c113d6d`, and the N38k allocation and its conditional diameter implication at `303db3b75`, §4. Freeze both allocations before seeing either outcome. In order (closed, open, u, invariant w, total w), they are

| allocation | closed | open | u | invariant w | total w |
|---|---:|---:|---:|---:|---:|
| D0d | .03 | .04 | .06 | .025 | .10 |
| N38k | .045 | .09 | .05 | .07 | .22 |

Every entry denotes an exact rational. N38k tightens the u target from .06 to .05. Each allocation requires its own full accounting.

## Signed inequalities

Write ε = 6·8δ·5⁵ + 5⁶((1+285δ)¹¹−1), δ=2/10²⁰. Each true raw value lies in its rounded value ±ε. The published true M floor exceeds 1/8 and hence the lower rounded endpoint exceeds 1/8−2ε>0. For the first three targets, minimize (1+t)M²−X by taking the lower M and upper X endpoints, with X=U0,U,Z respectively. For either w target, minimize A+Z−V′−(1−t)M² with lower A,Z and upper V′,M. The (A,V′) pairs are (U0,V0) and (U,V). Thus the three unsquared raw errors in each w lower bound sum to −3ε. Reversing all endpoint choices gives a valid upper bound at a realizable point. Dependency among errors only makes the box enclosure conservative.

## Independent representation and exact arithmetic

Use the eight sign triples in {−,+}³. A proper rotation aligns the first vector to the positive first axis, then puts the second in the first two coordinates with nonnegative second coordinate. On parallel or zero vectors an arbitrary compatible completion suffices. The signed inverse parameter v/(1+|a|) covers the poles and equator. Its three vectors fit (s,0,0), (u,v,0), (w,z,h) inside [0,1]×[−1,1]×[0,1]×[−1,1]³. Every point of each enlarged box gives unit quaternions, including points outside the parameter balls. The sign of h retains orientation.

For the three D_i=1+|t_i|² and D=D₁D₂D₃, the chart numerators of the invariants p,q,r,ω are 4su, 4sw, 4(uw+vz), 8svh with denominators D₁D₂, D₁D₃, D₂D₃, D respectively. Lift the mean to D and all remaining raw moments to D² by multiplying each monomial by its unused denominator factors. Add or subtract εD before squaring the mean. Charge each remaining raw error in units εD². This gives the exact signed numerator on a common strictly positive denominator, including the signed triple product and its square. Each group has total degree at most four.

For each axis with root lower endpoint l and width b, a degree-k power xᵏ contributes to the i-th degree-four Bernstein coefficient the sum over j≤min(i,k) of binom(k,j) l^(k−j) bʲ binom(i,j)/binom(4,j). Use a common rational denominator for the power array, then positive integer scale 12 on each axis. Every scaled Bernstein coefficient is integral. On a half split, unaveraged de Casteljau neighbor sums at level j give coefficients with implicit denominator 2ʲ. Align them to a common factor of 16. The smallest control divided by the carried scale is a rigorous lower bound on the **cleared numerator**. This value is never reported as a physical ratio margin.

## Partitions, replay, and decisions

One invocation checks one allocation, target and sign triple. Serialize the binary partition in preorder. A digit 0–5 bisects the corresponding parameter at the midpoint. A P leaf must have minimum control at least zero. A ? leaf is unresolved. Descending both children proves the root is tiled. Malformed, trailing or truncated tapes and false P leaves are rejected. The verifier recomputes the margins and status even if different values appear in the input receipt.

Generation chooses the longest side relative to its original width, breaking ties in (s,u,v,w,z,h) order. Its fixed budget is 2,047 nodes, depth ≤18, with a half share of remaining nodes reserved for the first child. Replay allows any midpoint axis at each split under the same total and depth caps. Over-budget partitions or timeouts remain unresolved. A cell with a negative lower coefficient can still contain only passing points.

For each allocation, run or independently replay all 40 roots (eight chart signs × five named targets) against the same sealed CSV. Record a manifest keyed by all 40 distinct pairs with the digest and receipt paths. Report uniform cap-one PASS only if every exact recomputation yields CERTIFIED_ROOT; any missing root leaves the allocation unresolved unless a violation was certified. A concrete point may be supplied as six exact rationals in a named sign chart. Its directly evaluated upper signed bound must be strictly negative for a VIOLATION of that target. Zero or positive upper is inconclusive. Preserve all partitions, witnesses, command output, exit statuses and file digests, including unresolved and failed attempts. A violated allocation does not decide a different allocation. Even a joint cap-one PASS leaves the N38k full-rim hypotheses open.

Run `d0d_signed_chart_review.py --generate -- COEFF DIGEST D0d +++ closed`, or `--replay TAPE_JSON --` in place of `--generate --`. For point checks use e.g. `--point=0,0,0,0,0,0 --` before the same five positional arguments. A replay result concerns only that supplied root. Both allocations and all eight sign orientations are named explicitly when reducing results.

**Resources and controls.** Per component or synthetic-control invocation, one niced CPU, 180 seconds, 512 MiB address-space cap, zero GPU. Take a fresh ym-mon sample, claim and release, and preserve error output. Run synthetic controls first on invented coefficients only. Expect agreement at all signed perturbation endpoints across both allocations and eight signs, correct dyadic reparametrization on all six axes, a square that certifies after one split, and rejection of malformed tapes and a false proof leaf. For the physical tables there is no preregistered prediction of a sign. Record PASS, VIOLATION or UNRESOLVED by the criteria above. Physical evaluation awaits independent input acceptance and separate PI scheduling.
