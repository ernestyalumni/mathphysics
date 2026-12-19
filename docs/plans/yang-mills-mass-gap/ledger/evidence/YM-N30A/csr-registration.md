# YM-N30A-CSR | Registered lossless sparse export and first-band N30c correction

## Input and design

Use only the already frozen N30A raw graph artifacts identified by the SHA-256 receipts in YM-N30A-signed-rotor-control, and the signed source at ee938c525. No CG coefficients, spin networks or lattice configurations will be generated in this export. This is a derived CPU arithmetic and file-format check suitable for a later independent GPU sparse-matrix task.

For each one- and two-cube graph export the physical J1 magnetic matrix $M$ in standard CSR:
- row pointers in little-endian uint64, length $n+1$;
- column indices in little-endian uint32, length nnz;
- signed values in little-endian IEEE-754 float64, length nnz;
- electric diagonal $K$ in little-endian float64, length $n$, in the original graph state order.

Keep every stored signed source entry without rounding, threshold pruning or symmetrization. Sort columns within each row. Verify all indices, uniqueness of entries, and the expected source dimensions 32/868 and nonzero counts 192/9992. Keep the original graph topology, basis order, vacuum index and analytic face-phase alignment in a JSON metadata file. The manifest names these arrays, numerical types, shapes, byte lengths and SHA-256 digests.

Also export the rectangular matrix of the already existing full magnetic images, with columns in order vacuum and positive-character-aligned first-band states and rows the distinct reachable output basis keys in lexicographic label/intertwiner order. Preserve every stored value and include the output electric diagonal and row-state metadata. The source's resolved reachable counts are 40/111, with resolved outside-J1 counts 18/39; keep any unresolved stored entries as-is in the export. This auxiliary matrix is only the reachable vacuum/first-band image, not a full J2 operator.

## Decision rule and predictions

Decode the binary files independently of their writer's CSR construction and require exact value/coordinate round-trip equality to the given input arrays (including the electric diagonal). Compare the primary matrix's symmetry residual with its source; no symmetrization is permitted. Require CSR and direct signed-sparse row products to match an explicitly deterministic test vector $x_i=((i\bmod13)-6)/7$ and its Hamiltonian linear combination $Kx-0.1Mx$ within $10^{-12}$ absolute residual. This is a storage-convention check, not a finite-coupling spectral computation.

For the auxiliary image verify that its reconstructed outside-J1 Gram at energies 13 and 16 yields the first-band correction of YM-N30c:
$$
 C=-\frac{B_{13}}7-\frac{B_{16}}{10}
   =-\frac{I}{40}-\frac{3}{112}(D+A).
$$
Here $B_e$ denotes the Gram of already frozen signed magnetic image columns on first-band basis states at electric energy $e$. The vacuum has no outside image. Compare the correction to the exact expression and to the difference of the full and rectangular first-band gap matrices in the N30A summary, with $10^{-10}$ absolute tolerance as originally registered. This reduction uses the same stored full intermediate vectors, with no new CG or full-spin computation. Any missing coordinate, sign or disjoint Gram result is a failure. A different-model-family reader remains required for reliance on the underlying signed matrix calculation.

Use one low-priority CPU, fresh resource sample and claim, <200 MB and a five-minute cap; no GPU. Preserve manifests and output receipts. The export is useful for later sparse matrix–vector work; no Lanczos or physical gap estimate is registered here.
