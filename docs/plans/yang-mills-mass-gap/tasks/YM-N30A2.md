# YM-N30A2 | Weekend signed J2 energy-cutoff and full J1 local correction packet

## Prerequisites

Use the N30A signed prototype and raw CSR/Gram receipts, the analytic N30 first-band note, and the local spin-elimination correction of N30c at 35f758349. The case is the finite open $3\times2\times2$ vertex SU(2) rotor, with a one-cube control. The existing matrix code is at `ledger/evidence/YM-N30A/signed_rotor.py`, and its lossless CSR exporter is in the same directory. Keep all further work on a separate branch and follow the measurement registration, independent-reader and resource-claim protocol. No physical continuum inference.

The following lanes can be assigned independently.

## Lane A. Full retained-space local correction on J1

Generate all one-magnetic-insertion images from every rectangular J1 physical basis vector, not just vacuum and first band. Since each marked twice-spin changes by one, the reachable outside labels are at most two. Keep all intermediate invariant multiplicities and signed entries. Reuse the exact face phase convention and verify Hermiticity, orientation reversal and the existing first-band Gram controls.

Implement the symmetric correction formula of N30c across the retained basis:
$$
 C_{pp'}=-\tfrac12\sum_{q\notin P}M_{pq}M_{qp'}
  \left[(E_q-E_p)^{-1}+(E_q-E_{p'})^{-1}\right].
$$
Each nonzero single-face path has denominator $6-3r+h$ with $r$ lowers $1\to0$ and $h\ge1$ raises $1\to2$. Enumerate all actual denominators on the finite graph and check that none vanishes. Report negative-denominator counts separately; if the $r=3,h=1$ case is absent in this graph, include an independent admissible local fixture for its convention rather than silently replacing all denominators by absolute values.

Construct a second reduction by local overlapping-face commutators (or have a separate model family write it), so the correction sign and locality can be tested without relying only on the global formula. Check Hermiticity, zero vacuum outside contribution and the complete first-band correction $-I/40-3(D+A)/112$. A returned path must change back at least one raised spin, hence identical or edge-sharing marked faces suffice. Exercise a disjoint-face commutator control. Future finite-coupling matrix checks use $PKP-uPMP+u^2 C$ and require separately registered coupling points, expected branch order and independent residuals.

## Lane B. J2 and energy-cutoff physical basis

Introduce a cap on twice-spin labels $n_e\le2$ together with an electric energy cutoff $K\le E_{\max}$. Candidate pilot cutoffs are $6,9,12,13,16$ followed by larger values only after the basis size and memory estimate are registered. These first cutoffs exercise the vacuum, first band and every already known marked energy channel.

A sparse enumeration can first choose the parity support (the edges of label one): on one open cube there are 32 even supports and on two 512. Assign label two only on its complement, with partial energy budget and local admissibility pruning. A vertex with incident labels has invariants only if the sum is even and each twice-spin is at most the sum of the others. For up to four slots its multiplicity is the number of common intermediate twice-spins in its two allowed pair coupling ranges (unused slots have label zero). Include the product of all vertex multiplicities in the rank, and actually enumerate the corresponding invariant basis vectors.

An independent reader should count the ranks and energy histogram from a different algorithm, such as a frontier dynamic program along the two slabs or a direct constrained edge-label assignment with vertex closure checks. Freeze both enumerators and the rank/energy acceptance checks before running. Check the one-cube and J1 restrictions against their existing exact dimensions, and validate that the new energy-filtered J2 basis contains every known first-band intermediate vector by $E_{\max}=16$.

The following analytic complement bound is available for the full physical rotor. If any edge has twice-spin $n\ge3$, then that edge costs at least $15/2$ and the sums of other twice-spins at its two endpoints are each at least three by vertex invariance. Their energies sum to at least nine, so the total is at least $33/2$. On the bipartite simple open cubic graph the odd-label support has even degree at every vertex and is a union of even cycles. Hence the sum of twice-spins is even, and $K$ is integer, so this cost is at least 17. For an integer cutoff, the complement of the J2 energy-cutoff space therefore satisfies
$$
 K_Q\ge E_{\rm out}:=\min(E_{\max}+1,17).
$$
In particular through $E_{\max}=16$ the retained space includes all full physical states at the stated energies. Larger J2 cutoffs improve some intermediate directions but do not raise this automatic full-spin complement bound beyond 17.

Generate the sparse signed magnetic matrix in this basis with the verified vertex/intertwiner convention. An independent reducer must check symmetry, vacuum norm, first-band coefficients, per-energy Gram, and reversed traversal. Add local CG and intertwiner projection tests for any new labels up to three when computing one-hop outside states. No dense unprojected link tensor is required.

## Lane C. Sparse variational computation and full-Hilbert enclosure

The binary CSR manifests of N30A-CSR provide a starting import check. A future C++/CUDA reader should decode the declared little-endian row pointers, columns and values with the provided basis metadata and verify the stored digests. First reproduce the deterministic direct/CSR vector product and a CPU/GPU comparison on the 32/868 J1 matrices. Use both GPUs only with fresh machine samples and coordination claims. Any larger J2 matrix or coupling scan is a separate registered measurement with a memory and runtime budget.

For a retained space $P$ selected as in Lane B, generate the discarded one-hop images $B=QMP$ independently (from J2, intermediate labels up to three suffice). The complete complement energies of these images may exceed the cutoff, so do not drop them when building a residual or Schur estimate. Obtain an explicit upper bound on $B^*B$ (exact local Gram, directed operator norm estimate, or another checked upper quadratic-form bound). The full complement energy bound uses $\|M\|\le F=11$ and the $E_{\rm out}$ of Lane B:
$$
 QHQ\ge(E_{\rm out}-F|u|)Q.
$$
For a trial energy $\lambda<E_{\rm out}-F|u|$ the full Schur complement on $P$ satisfies
$$
 PHP-\lambda P-\frac{u^2 B^*B}{E_{\rm out}-F|u|-\lambda}
 \ \le\ S(\lambda)\ \le\ PHP-\lambda P .
$$
Combine the two finite Hermitian matrices with verified inertia or directed eigenvalue/residual enclosures to bound full vacuum and excited levels, then subtract intervals for the gap. A floating Lanczos eigenpair alone supplies a Ritz candidate or upper bound, not the certified full-spectrum enclosure. For unresolved return bounds record the failure explicitly and consider a higher cutoff or refined energy-resolved complement.

Before finite-coupling tests, freeze the coupling values, symmetry sectors or branch ordering if used, prediction for the second-order behavior and validation rules. Use the one-cube positive quadratic coefficient, two-cube negative full coefficient, and rectangular J1 wrong positive coefficient as discriminating controls. A static sparse correction or compression must reproduce the exact weak-coupling band data before claiming improved finite-coupling behavior.
