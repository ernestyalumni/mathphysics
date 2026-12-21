# F9 independent CPU-only sample metadata control

After the complete first-prime CPU CSV sealed, the coordinator requested exact comparison to all originally frozen rational sample values before the primary GPU acquisition. This is a separate canonical metadata reader using the previously frozen 344-slot sample comparator. It reads only the sealed CPU CSV and sealed sample files. No coefficient generation, tensor contraction or primary binary is consumed.

Validate every canonical key and real/imaginary residue, require actual imaginary zero, every same-R matrix symmetric including both orientations, all 344 independently exact rational sample slots equal their raw modular reductions at the preselected first prime, and write canonical little-endian binary re/im pairs (480,439 records, exactly 3,843,512 bytes). Record complete CSV/binary/sample hashes after successful verification. A later complete CPU replay may reuse this exact canonicalizer at every preregistered prime.

One niced CPU under fresh monitor/claim/release, 180 s/512 MiB cap, after this source freeze and both sample and CPU pilot seals:

    python3 -B canonicalize_cpu_residues.py COMPLETE_CSV PRIME SAMPLE_DIR NEW_DIR

No new physical acquisition. Compare the later independently sealed GPU binary directly to this canonical CPU output using the earlier full metadata comparator, not a subset comparison.
