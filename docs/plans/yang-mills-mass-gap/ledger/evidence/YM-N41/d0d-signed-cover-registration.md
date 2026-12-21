# D0d prospective exact signed Bernstein cover source freeze

This registers the independent Cartesian cap-one signed chart generator, following the 99-invariant design `f0c113d6d1f6df4a03be64a2e78228ae15c2c0ea`, exact rank selection, and the separately registered 594-coefficient extraction. The distinct independent cover verifier is already frozen. No primary/verifier implementation has been used. This source is frozen before extraction coefficients or physical chart signs have been inspected or computed by this cover generator. **Do not execute this source on physical coefficients until the complete 594 raw and invariant coefficient comparison is sealed, the expected coefficient SHA is recorded in an execution addendum, and the PI confirms the cover launch.**

## Fixed signed targets

Use the two predeclared sufficient allocations independently. Ordered targets `closed,open,u,w0,w` have thresholds:

- D0d (tight): 0.03,0.04,0.06,0.025,0.10.
- N38k (relaxed elsewhere, tighter u): 0.045,0.09,0.05,0.07,0.22.

All are exact terminating rationals. Both use the signed D0c raw error epsilon, exact cap-one magnetic mean floor, and the lower signed polynomials and companion upper tests defined in D0d equations (5). The companion upper at a point is an exact unscaled physical cap-one upper polynomial; it does not include the positive chart denominator or an integer Bernstein scaling. None of the higher rim-spin tail is part of this stage.

## Integer chart polynomial and Bernstein construction

Use the eight sign triples in order `+++`, `++-`, `+-+`, `+--`, `-++`, `-+-`, `--+`, `---`. Each chart covers the rectangular root in s,u,v,w,z,h from the paper. For the unscaled stereographic quaternion coordinates, use scalar numerators `sigma_i(1-|t_i|²)`, vector-pair numerators `4su`, `4sw`, `4(uw+vz)`, and the oriented volume numerator `8svh`. Form each raw invariant polynomial numerator after clearing `D1² D2² D3²`. Use only `D1 D2 D3` to clear the raw M polynomial, so its exact square with the shifted epsilon is formed directly in the chart. These operations use sparse power polynomials and rational coefficients, and preserve the group total degree at most four.

Clear the common denominator of the signed-test numerator to integers. Transform each of six axes from its root parameter interval to degree-four Bernstein coefficients. The ordinary rational change-of-basis for a monomial t^m at degree four has denominators dividing lcm(1,4,6)=12, so multiply every axis transform by positive 12. The root array consists of exact integer coefficients scaled by the common rational denominator times 12^6. For bisection at a normalized midpoint, compute each degree-four line's left control i as `2^(4-i) sum_(j=0)^i binom(i,j) b_j` and right control i as `2^i sum_(j=0)^(4-i) binom(4-i,j) b_(i+j)`. These are the de Casteljau children multiplied by the common positive factor 16. Sign decisions therefore use exact integers without repeated denominator growth or floating-point rounding.

At each root, execute synthetic constant and one-axis affine Bernstein/midpoint controls. Also check the exact physical signed-test numerator against direct invariant evaluation at the root midpoint and the fixed held-out rational chart point; check the root array's independently weighted binomial evaluation at its midpoint agrees exactly with the sparse signed numerator. These checks verify the implementation's chart sign and conversion on fixed inputs, in addition to independent replay of all certified leaves.

Select a bisection axis by the largest absolute adjacent Bernstein-control variation in that axis. Ties use the least subdivided normalized side and then fixed order `(s,u,v,w,z,h)`. Visit the left child before the right. If all lower Bernstein controls are nonnegative, accept the cell. Otherwise evaluate the candidate exact rational midpoint for the companion upper signed polynomial. FAIL requires strictly negative upper signed at a realizable quaternion point; save its six chart parameters, three actual rational quaternions and upper signed fraction. A negative lower Bernstein control by itself never reports failure. Stop the cell unresolved at the fixed budget or depth cap.

## Partition schema, caps, and preserved partial state

One invocation handles exactly one budget/target/chart. Freeze a unique output JSON with keys `budget`, `target`, `chart`, `tape`, `status`, `witness`, `nodes`, `certified_leaves`, `unresolved_leaves`, `max_depth`. The preorder tape uses characters `0` through `5` for midpoint splits along axes s,u,v,w,z,h respectively, `P` for a certified leaf, and `?` for an unresolved leaf (also the leaf containing a reported failure point). Status `PASS` requires a complete tape with no unresolved leaf. Status `FAIL` requires an exact stored companion-upper witness; otherwise any uncovered leaf gives `UNRESOLVED`. A budget PASS needs all eight chart roots for all five targets. A concrete independently verified FAIL witness invalidates that budget's sufficient uniform allocation; the remaining chart/target pairs may be recorded as unexecuted for that budget. The other budget is considered separately. The status is about the cap-one signed sufficient inequalities only.

Use maximum 1024 visited nodes, depth 24, per chart-target invocation. The tape is checkpointed atomically after every decision, marking all not-yet-processed sibling subtrees `?`. The initial checkpoint is an unresolved root with tape `?`. Thus wall timeout preserves an explicit complete partial partition with uncovered branches represented, even during root conversion or a subsequent split. If an invocation exits nonzero, retain its last atomic checkpoint and classify its result as unresolved unless a previously sealed fail witness is independently verified. No automatic cap increase. Only a separate registration may change limits or test another target allocation.

Run one niced CPU, 300 seconds wall and 512 MiB address space per invocation after fresh sample/claim, releasing before the next. From the source directory:

    (ulimit -v 524288; timeout 300s nice -n 15 python3 -B d0d_integer_bernstein_cover.py --coefficients COEFFICIENTS --sha256 SEALED_SHA --budget D0d --target closed --chart=+++ --max-nodes 1024 --max-depth 24 --output JSON)

Use fresh unique outputs on the mounted Expansion drive. The cover execution addendum will freeze the final exact coefficient SHA, PI launch authorization and ordered per-budget work. The separate verifier independently replays complete midpoint partitions and evaluates concrete upper witnesses at exact rational parameters. No sign or hardware acquisition is reported by this freeze.
