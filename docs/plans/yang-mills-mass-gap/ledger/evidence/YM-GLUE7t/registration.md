# GLUE7t registration — exact common-symbol transport controls

Source pin `5b1fe452c`, YM-GLUE7 §5 (10), and GLUE6 `236776ce2` §5. This packet concerns exactly rational finite joint symbol laws. Freeze this file, the source, fixture table, and control driver before any execution. There is no Wilson lattice measurement, physical start-grid or cell-row construction, gauge quotient optimization, or contraction prediction in this packet.

## Input and output schema

Input JSON has `left` and `right` lists of records `{common,terminal,mass}`. `common` is a string ID for the complete common symbol. `terminal` is a fixed-length ordered JSON list of string IDs for terminal coordinates. `mass` is an exact rational string (integer, fraction, or exact decimal) or JSON integer. Binary floating-point values are rejected. Both joint laws must be nonnegative, normalized to one, and use the same terminal dimension. Duplicate law rows are aggregated, zero rows removed after validation. Empty terminal vectors are allowed. An invalid law is an input error rather than a common-marginal impossibility.

Certificate JSON schema tag `glue7-finite-transport-v1` includes `status` and `terminal_length`. For unequal common marginals, status `impossible-common` has an exact `common_mismatch` row `{common,left_mass,right_mass}`. For equal common marginals, status `optimal` has `raw_hamming_cost`, sparse `coupling` rows `{common,left,right,mass}` with positive rational masses, and `dual` containing `left`, `right` tables `{common,terminal,potential}` and `objective`. The cost is the expected integer number of mismatched terminal coordinates, without division by the terminal dimension. No independent redraw of the common symbol is allowed. All fractions are exact and canonical in the generated output. Potential entries in a generated certificate are integers; the verifier accepts exact rationals too.

The program selects the lexicographic first common marginal mismatch when one exists. For each feasible common slice, clear the LCM of its rational marginal denominators and solve the transportation problem by integer-capacity successive shortest augmenting paths using Bellman–Ford on the residual graph. Forward transportation arcs have capacity one greater than the entire slice mass in integer units, and reverse arcs can reroute positive flows. The dual comes from shortest residual distances with a zero edge from a virtual source into every slice vertex. Verify the certificate in a separate code path that never calls the transport solver. It reconstructs both exact joint marginals and raw cost, checks every within-common dual inequality and equality on positive flow, and verifies that the exact primal and dual objectives coincide. A certificate of impossibility must verify the reported unequal common marginal against the supplied laws.

## Frozen controls and predictions

The immutable input table is `finite_symbol_transport_fixtures.json`.

| Fixture | Expected status | Expected global raw cost or witness |
|---|---|---|
| tiny-positive | optimal | 1/1000003 |
| zero-duplicate-rows | optimal | 0 (aggregate 1/6+1/6, remove zero row) |
| impossible-common-marginal | impossible-common | common a, left 1/2, right 1/3 |
| shared-common-locked | optimal | 2, despite coincident terminal marginals |
| rerouting | optimal | 1; only positive rows 010→011 and 100→000, mass 1/2 each |
| unequal-slice-mass | optimal | 1/2 (1/6 plus 1/3) |
| empty-terminal | optimal | 0 |

The common-locked fixture collapsed to one common ID must give cost 0 (separate control). The rerouting cost matrix in lexicographic row/column order is [[1,1],[1,3]]. The naive first cheapest-edge choice 010→000 forces cost 2 globally. The registered optimum 1 requires the alternate pairing, and the algorithm can reroute the earlier edge. The unequal-slice control guards against accidentally normalizing conditional costs and summing them without the common marginal weights. The tiny positive cost must remain strictly positive with exact rational arithmetic.

The verifier must reject eight mutations: false raw cost zero in the tiny-positive fixture, altered coupling marginal, changed common symbol, infeasible dual potential, false impossibility witness, unnormalized law, binary floating-point input, and unequal terminal vector lengths. Preserve generated certificate JSONs before verification. If an assertion fails, keep partial output and exit status, document the discrepancy and freeze any correction before another run.

## Execution and decision

Single niced CPU, wall cap 60 seconds, address space 100 MiB, no GPU. Before claiming take `ym-mon -1` and record/release the resource claim. Choose a fresh output directory on the mounted Expansion drive. From the evidence directory:

    (ulimit -v 102400; timeout 60s nice -n 19 python3 -B finite_symbol_transport_controls.py finite_symbol_transport_fixtures.json OUTPUT)

Capture stdout/stderr, exit status, and SHA256 of all certificates and summary. Expected output is eight valid exact fixture certificates (seven base plus common-collapse), unique optimal rerouting plan, and eight rejected mutations. Any mismatch is a failed finite control. Another reader should independently inspect the primal/dual certificate and mathematical reduction before the program relies on it. This same-family implementation does not establish any physical Wilson bound.
