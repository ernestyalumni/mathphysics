# YM-GLUE7t — Exact finite-symbol transport through terminal marginal reduction

## Result

A rational joint law of common symbols and terminal symbol vectors admits a common-preserving coupling if and only if its common marginal agrees with that of the other start. The raw-Hamming objective in GLUE7 (10) depends only on the terminal read-outs, so the active histories can be pushed forward to these joint marginals and the reduced optimal coupling lifted exactly by conditional histories. The resulting finite transportation problem decomposes over the common symbol. Integer-cleared min-cost flow produces rational coupling weights, and an exact rational verifier certifies feasibility, raw expected Hamming cost, and optimality using matching primal and dual witnesses. This is a finite-symbol calculation and conditional reduction.

## Labels

The mathematical reduction and integer-transport proof are **conjectured** natural-language derivations pending independent review. The fixture registration is `ledger/evidence/YM-GLUE7t/registration.md`. Control execution and its receipts are recorded separately. No physical Wilson input is obtained.

## Evidence and derivation

Opened source pins `mathphysics@5b1fe452c:docs/plans/yang-mills-mass-gap/notes/YM-GLUE7-enlarged-outcome-cone.md`, §5 equations (10)–(11), and `mathphysics@236776ce2:docs/plans/yang-mills-mass-gap/notes/YM-GLUE6-global-transport-clustering.md`, §5. GLUE7 constructs approximate rational cell-history laws with a real within-cell Haar lift. The present algorithm consumes their exact finite rational marginals if supplied.

### 1. Exact common and terminal reduction

Let \(p_i(c,h)\) be the full joint probability of a complete common-history symbol \(c\) and active history \(h\) from start \(i=1,2\). The terminal-coordinate vector is a deterministic read-out \(x_i(c,h)\) to a common ordered finite alphabet product. Define the joint laws

\[
P(c,x)=\sum_{h:x_1(c,h)=x}p_1(c,h),\qquad
Q(c,y)=\sum_{h:x_2(c,h)=y}p_2(c,h).
\]

Every full-history common-preserving coupling projects to a transport array \(\gamma(c,x,y)\) with

\[
\sum_y\gamma(c,x,y)=P(c,x),\qquad
\sum_x\gamma(c,x,y)=Q(c,y).
\]

Conversely, given such an array, choose the active histories independently conditional on each coupled triple according to \(p_1(c,h)/P(c,x)\) on its preimage and \(p_2(c,h')/Q(c,y)\) on the other. A positive array entry has both denominators strictly positive. Summing the resulting weights over the other history recovers each original joint history law exactly, and the common symbol is identical. The original terminal cost is unchanged. Therefore the reduced transport infimum is the exact full-history infimum for the raw terminal-symbol cost in GLUE7 §5. The reduction can save state count if many histories share a terminal read-out. It assumes the objective depends only on the given common symbol and the terminal vector; an active-history-dependent gauge choice may require retaining additional coordinates.

Write \(m_1(c)=\sum_xP(c,x)\), \(m_2(c)=\sum_yQ(c,y)\). Summing the constraints in both directions requires \(m_1(c)=m_2(c)\) for each \(c\). This condition suffices: on every positive common slice of mass \(m(c)\), take \(\gamma(c,x,y)=P(c,x)Q(c,y)/m(c)\). Zero slices contribute no mass. The arithmetic implementation returns an exact mismatch witness if the common marginals differ. Equal unconditioned terminal marginals alone do not imply zero common-conditioned cost.

### 2. Optimization and exact certificate

For the raw Hamming distance \(H(x,y)=\sum_j1\{x_j\ne y_j\}\), minimize

\[
C=\sum_{c,x,y}\gamma(c,x,y)H(x,y)
\]

under the stated constraints. Each slice has a rational total mass and the full objective uses the original unconditional masses. There is no division of the objective by the terminal dimension and no summation of unweighted conditional costs.

On a positive slice clear the denominators of its rational row and column supplies with their least common multiple \(L\). Use a source linked to each left terminal by an arc with capacity \(LP(c,x)\), each right terminal linked to the sink with capacity \(LQ(c,y)\), and all left-right arcs of cost \(H(x,y)\) and capacity greater than the entire integer mass of that slice. Successive shortest paths in the integer residual graph augment the greatest allowed integer amount along each path. Negative backward costs allow earlier assignments to be undone. At every iteration the amount increases by a positive integer and is bounded by the integer mass. There is no need to iterate one link-symbol at a time or round a rational supply. The standard shortest-augmenting-path invariant (no negative residual cycle under a minimum-cost flow of its current value) gives an optimal integer flow. More importantly, the separate final certificate check independently establishes correctness even if the proposed computation were erroneous.

For each slice the transportation dual uses potentials \(a(c,x),b(c,y)\) satisfying \(a(c,x)+b(c,y)\le H(x,y)\) on every allowed pair. With feasible primal marginals, its dual value

\[
D=\sum_{c,x}P(c,x)a(c,x)+\sum_{c,y}Q(c,y)b(c,y)
\]

is a lower bound on any feasible cost. The computed flow makes every forward left–right arc available (the capacity was chosen strictly larger than total mass). A positive flow makes its backward arc of cost \(-H(x,y)\) available. Find shortest residual distances \(d\) from a virtual source with zero edges to every left/right vertex. Set \(a=-d(x)\), \(b=d(y)\). The forward inequality gives dual feasibility, and the backward arc gives equality wherever the flow is positive. A negative cycle causes certificate construction to fail. Otherwise complementary slackness gives exact equality \(D=C\). The verifier checks all marginals, common support, cost, and dual inequalities, and independently recomputes both objectives. Thus it certifies the rational upper (already proved by the primal) and the matching exact lower. It does not depend on the implementation's shortest-path choices.

One may use the primal array alone as a directed feasible upper even if a different optimization is attempted in the future. The present implementation requires primal and dual equality for its `optimal` status.

### 3. GLUE7 within-cell continuity and scope

For GLUE7's rational lifted heat-bath law, the finite symbols are actual cell IDs and within-cell Haar factors are independent conditional on entire histories. After lifting the reduced coupling to active histories, GLUE7 §5 pairs every common continuous output exactly, and pairs corresponding active terminal values identically whenever their terminal cell symbols agree. Hence the finite optimal symbol cost is the exact minimum raw Hamming cost of that particular approximate continuum kernel. This uses the paper's specific product within-cell law, not a generic quantization assumption. For arbitrary coarse symbols of a continuous shared random variable, sharing a symbol does not automatically enforce equality of its continuous representative. For a different conditional within-cell law the exact symbol cost is not automatically an upper on continuous raw Hamming.

The packet computes neither rational transition rows nor the exact common history marginal from the Wilson block schedule. The directed total variation budget in GLUE7 (9) and uniform start/enlargement enumeration in (11) are separate. A feasible rational array with cost below one on one input table alone does not certify (11). There is no physical Wilson contraction or continuum claim.

### 4. Reusable local interface

`ledger/evidence/YM-GLUE7t/finite_symbol_transport.py` uses Python's standard library only and exact fractions/integer capacities. Invoke `python3 -B finite_symbol_transport.py solve INPUT.json CERTIFICATE.json` to write a new certificate, and `python3 -B finite_symbol_transport.py verify INPUT.json CERTIFICATE.json` to independently check it. The schemas and exact fixture predictions are fixed in the registration. The reader accepts arbitrary finite string IDs, fixed-length terminal vectors (including none), duplicate rational law rows and zero mass rows. It intentionally requires normalized joint laws and equal vector dimensions, and supplies an infeasibility witness only for unequal common marginals of valid probability laws. This avoids conflating an invalid law with a genuine obstruction to the common constraint.

## Not done / not checked

No physical input table, lattice run, directed SU(2) cell-weight construction, full-history enumeration, cone-specific gauge improvement, or uniform start comparison was performed. General large-state runtime and memory scaling are outside the registered tiny fixtures. The exact certificate allows independent review of every result without solving the network again.
