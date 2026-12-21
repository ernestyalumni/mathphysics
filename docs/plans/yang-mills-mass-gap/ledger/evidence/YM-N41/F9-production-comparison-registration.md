# Independent F9 combined production comparison

This is a read-only cross-check against the complete GPU production spool from
source ca621938600ecc2e13641592c105b3e483e94e0a and the independently registered
54-prime CPU spool, source bcdce49f8. It does not alter either spool. The
independent CPU inventory and exact rational sample checks have already been
registered. The first prime pilot agrees byte-for-byte.

The new adapter consumes the externally committed GPU inventory, combined
budget, projection map manifest and source seal digests. It checks the primary
inventory against the independently enumerated prime list, exact reduced and
Fourier bounds and clearings, and input seals. The independent CPU source and
its canonical sample/symmetry receipt must bind every compared prime. A
four-prime primary batch is compared only after the batch and each of the
corresponding CPU prime manifests are sealed. The adapter compares all raw
bytes in canonical order including both matrix orientations and explicit zeros,
reports the first differing logical slot if any, and rechecks both binary
hashes. It checks all fourteen complete batch receipts when run in `all` mode,
including the final two-prime batch and independent CPU batch manifest chains.

Prospective decision rule: one mismatch, missing receipt or incorrect seal
fails the requested comparison. All 54 matches compare 25,943,706 logical
slots of two uint32 residues and 207,549,648 bytes. A passing comparison
certifies arithmetic parity of these independent implementations on the same
sealed arrays. The physical coefficient generation, cutoff tail, full sign,
and spatial and continuum implications are separate obligations.

Use a fresh CPU monitor and one niced CPU (60s/512MiB cap) for each comparison.
No GPU acquisition, no speculative prime changes, no retry on a mismatch.
Retain partial or failed logs. Source-only registration, no primary complete
production outputs have been read in this adapter lane before freezing.
