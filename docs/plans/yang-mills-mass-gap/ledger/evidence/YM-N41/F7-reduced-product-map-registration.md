# N41F7 prospective cap-one factorized reduced-pair invariant product map

This exact representation-theoretic control tests the product-map derivation YM-N41F7-reduced-product-map.md at e1e1d774a against the already verified complete cap-one direct coefficient calculation F2 and F4r. It does not create new H rows, new physical moment pair matrices, or new physical ancestor evaluations. The cap-two map capacity and physical coefficient pair calculation require separate registrations.

## 1. Pure algebra map stage

Source reduced_product_map.py constructs exact reduced local product scalars by direct E0 color_inverse, product_terms and color_forward, using one nonzero highest embedding component to extract each scalar. It then checks reconstructed products against the complete direct local product table for every local color input pair. At K=1 there are 25 input pairs; all comparisons must pass exactly. Local output labels preserve the original spin j and the local twice-color c. No magnetic dual is substituted for the embedding in this value product. The cached pure color magnetic network uses both original intermediate coupling paths, total twice-color R, the two local color triples and the target local color triple. It combines the normalized two-stage **value dual** for each total-center function, the local product embedding, and the target common singlet column, then multiplies by the dimension R+1 of the original total color once. It is independent of the original input and output spin j labels except via the separately computed local reduced scalars.

Use cap K=1. The allowed total-center key format is the F4r nine-integer tuple (n1,n2,n3,r1,r2,r3,ell,R,A), repeated twice, with even twice-color labels and A=R/2. There are 45 center keys and 731 logical ordered same-total-color pairs, with all 99 possible target Fourier invariants (j1,j2,j3,R1,R2,R3), j_i<=2 and admissible local color triangle. There are 15 invariant linear keys at R=0, all independently checked by exact F4 dual expansion and old linear Fourier extraction to map to their identical target (n1,n2,n3,r1,r2,r3). The sparse factorized map must cover all 731 logical pair columns, even if a column or entries vanish; nonzero count is not predicted.

Output directory files:

- local-reduced.csv: header n,r,m,s,j,c,num,den. Exact nonzero reduced scalar entries in lex label order.
- pair-to-fourier.csv: header l_n1,l_n2,l_n3,l_r1,l_r2,l_r3,l_ell,l_R,l_A,r_n1,r_n2,r_n3,r_r1,r_r2,r_r3,r_ell,r_R,r_A,j1,j2,j3,R1,R2,R3,num,den. Order same-total-R ascending, left/right total-center key lex within R, output Fourier key lex. Exact nonzero rational coefficient entries; all missing entries zero.
- manifest.json: exact cap, number of center/logical pair/nonempty pair keys, sparse map and local coefficient counts, complete local input-pair comparisons, invariant linear controls, color-network cache statistics and both file hashes.

The primary also requires two explicit controls. For left center key (1,1,0,2,2,0,2,2,1) and right center key (0,0,1,0,0,2,0,2,1), the coefficient of the odd-orientation target (1,1,1,2,2,2) must be nonzero. This uses a nontrivial common total color rather than just multiplying an invariant by a constant. For the two local color triples (2,2,0), both intermediate and total color zero, and output colors (0,0,0), replace the two-stage metric dual in the center-value expansion by its embedding columns. The color-network factor must change. Both controls are exact and are recorded in the manifest.

The independent source must freeze before either map output is read. For every logical same-color cap-one input pair, use the independent direct older F4-style total-value dual expansion into the two raw ancestor matrix-entry triples, the exact ancestor pair product/recoupling, and target color singlet extraction, then multiply by R+1. Compare every exact entry of every 731-by-99 logical column/image, including all zeros, to the factorized output after both source seals. It does not use the factorized local product or color-network implementation. Independently check the linear invariant normalization and an applicable mutation of the dimension factor; the complete direct map equality also checks original coupling paths. The local scalar decomposition is explicitly checked by the complete local magnetic product reconstruction in the primary. If convenient, the independent reader can record a second direct reduced local table as an extra control. No physical coefficient input is needed.

CPU only, one niced desktop core, wall cap 180 s, 512 MiB virtual memory, fresh ym-mon and claim/release. The independent direct-map reader has separately frozen bounded resources. Commands from the evidence directory only after both source freezes and PI dispatch:

    python3 -B reduced_product_map.py map 1 NEW_MAP_DIRECTORY

No run of its supported cap2 option is authorized by this registration. Freeze the exact sparse map and independent comparison before stage 2; preserve any failure/partial output and no retries without an amended registration.

## 2. Known-target apply control

After exact map agreement, use that sealed cap-one map directory and the previously sealed complete F4r reduced physical tables, whose exact hashes are

- reduced-mean.csv: c059f6d96f1bde44aae8c0ed7c12dbf4edc946c3d62c2854833fa84568f50489.
- reduced-pairs.csv: 175e214999a1320422979601390ce1821beba0e8f03229b3f2afb6f40ba13fd8.

The apply source verifies all input hashes, expected shapes and key order, all 15 mean keys and all 3655 pair values, and the exact map file seals. It accumulates the entire invariant Fourier output with exact Gaussian rational coefficients using the sealed factorized map; M uses the matching invariant linear key with coefficient one and permitted degree zeros. Output the same 594-row Fourier CSV schema/key order as F2/F4r. Source does not read the F2 target. Require exact byte agreement with the separately sealed F2/F4r Fourier SHA 011f6d4ced470b6a2e2e210ea834aae438e50e158d0154d4298058d4f4f88e2b. Thus all moments agree, including orientation and highest pair channels already verified in F2. This is a known-target check on the actual reduced cap-one source values and new sparse algebra, not a new lattice measurement.

One niced CPU, 60 s wall cap, 512 MiB virtual memory, fresh monitor/claim/release after PI dispatch:

    python3 -B reduced_product_map.py apply SEALED_MAP_DIRECTORY SEALED_F4_REDUCED_DIRECTORY NEW_FOURIER_CSV

Seal inputs, outputs, exact comparison and resource receipts. Raw physical reduced or Fourier values remain in the private evidence archive. The algebraic map itself is a deterministic representation identity independent of unpublished physical values; its exact result and provenance may be recorded in public research notes subject to the existing integration rules.

Passing these controls validates the factorized cap-one reduced-pair product-to-invariant map. It does not establish cap-two map capacity, acquire cap-two physical moment matrices, or prove the uniform signed row inequality or continuum mass gap.
