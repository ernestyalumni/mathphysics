# F5d — prospective exact dual witness for the diagonal-shift certificate class

The F5r scout on the known finite cap-one signed polynomials found no diagonal representation-normalization shift certificates. This follow-up seeks a rigorous negative result for that *restricted Gram class*. A successful witness leaves the independently established uniform Bernstein signs intact.

If Q is the directed Hermitian Gram in the original orthonormal cap-one ancestor basis, and I_n projects onto original label triple n, an exact certificate of impossibility of (2) is any finite family of rational real vectors v_j and weights α_j≥0 satisfying

\[
 \sum_j\alpha_j\|I_n v_j\|^2=d_n \quad\text{for all }n,
 \qquad \sum_j\alpha_j v_j^\mathsf{T}Qv_j<0 .
\]

Indeed Y=Σα_j v_j v_j^T is positive semidefinite, and Tr(Y(Q+Σλ_n I_n))=Tr(YQ)<0 for any shift with Σλ_nd_n=0, impossible for a positive semidefinite shifted Gram. This verifies an obstruction also to non-strict PSD shifts, with no numerical witness reliance.

Known-target inputs and seven lower polynomials as in F5r, unchanged sealed F4r tables. The deterministic scout uses one coordinate unit vector with smallest Q diagonal per original label sector (tie increasing original index), then repeatedly solves a floating LP minimizing d·λ subject to q_j+w_j·λ≥0, where q_j=v_j^TQv_j and w_j,n=||I_n v_j||² are exact rational quantities converted to floats only for that search, with otherwise free λ. If its objective is numerically positive (>10^-9), convert negative inequality marginals to nonnegative rational weights by clipping and flooring to a 10^-10 grid. Scale the weights downward by min(1,min_n d_n/(Σα_j w_j,n)) using positive denominators only, then fill each remaining group deficit with its initial unit vector. Test the two exact witness identities above. If verified, seal sparse vectors, weights and exact negative sum; otherwise unresolved. If objective is not positive, form numerical eigenvectors of Q+Σλ_n I_n and append up to eight with eigenvalues <−10^-9, rounding each entry to the nearest multiple of 10^-8; retain the exact nonzero vectors and evaluate q,w rationally. Fixed cap 20 LP iterations per target. Solver failure, inability to round to an exact negative dual, or reaching the cap is unresolved. No external solver certificate relied on.

Predict at least one of the seven matrices admits a rational dual witness; the five known-positive Bernstein tests may also fail this restricted Gram class. Exact negative witness verifies only diagonal-shift impossibility. Preserve all outputs and failed attempts. Independently verify every accepted sparse vector/weight witness on a separately reconstructed exact Q, including the original normalization d_n and exact rational negative trace. One niced CPU, 300 s/512 MiB each, already installed compatible system Python NumPy/SciPy for heuristic only, no GPU, new data or physical claim.


Executable output schema JSON tests list, same seven target/bound strings, decision OBSTRUCTED or UNRESOLVED, witness null or {trace: exact fraction string, vectors:[{alpha: exact fraction string, entries:[[zero-based original-basis index, exact fraction string],...]}]}, reason and iterations. Use exactly the independently checked F5r raw reconstruction. The primary checks its own rational witness before sealing. Independent reader must not use this module or search results beyond the sealed candidate vectors/weights; reconstruct Q separately. Source freeze only.

