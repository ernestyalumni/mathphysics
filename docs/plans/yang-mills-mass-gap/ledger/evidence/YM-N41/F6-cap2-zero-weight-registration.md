# N41F6 prospective complete cap-two zero-weight and total-center H export

## Scope and pinned dependencies

F4r has passed both exact independent cap-one total-color coefficient reconstructions (225b9d7e5, independent 689c46029). F3 completed the four selected complete cap-two raw open-H/PH blocks and all independent checks (2c2982b8e). N41F4 proved that only original ancestor rows of total magnetic weight zero are needed for the central total-color coefficient transform; N41F2/F4r verified the cap-one normalization and all six direct polynomials. This new host-only exporter implements that restriction for all 27 cap-two fixed rim-spin blocks, retains the raw zero rows and accumulates their associated total-color center H/PH coefficients. It does not evaluate any physical ancestor, pair coefficients, compute a moment or open a GPU. The later cap-two reduced paired moments and all-ancestor Fourier sign are separate registrations.

This branch uses the unchanged F4r map and the F3 open-row generator source (declared F3 source dependency ac9e924e6 reapplied locally, no change to its implementation). The fixed physical grid remains exactly the earlier cap-two 20-digit lower coefficients through n=16. The independent higher-grid reference SHA e6945ff9884915f324c0b9ad0ad3be97510bf51c1d02398c28462f9a74672897 and prior cap-two physical host manifest eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4 are frozen before acquisition.

## Complete zero-weight source, center map and streamed generation

Use y=14, g=285, full global compact output projection size99, shared single-replica degree8. Each original ancestor triple of forward E0 matrix entry labels (n_i,p_i,q_i) contributes to the raw source iff \(\sum_i(p_i-q_i)=0\). Completeness of this exact restriction follows from the weight addition in the F4 total-color proof. For all 27 label triples there are exactly 630 such raw rows. Their allowed target total-center keys \((n_1,n_2,n_3,r_1,r_2,r_3,\ell,R,A)\), with twice-spin r_i,ell,R even and A=R/2, also number exactly 630. Multiplicities for total twice-color R=0,2,4,6,8,10,12 are (99,204,183,99,36,8,1). No other mode is evaluated as a center row.

Use the exact F4 total-forward coefficient transform and corresponding value inverse, with complete intermediate ell channels and original n labels. Verify exact inverse composition in both directions on all630 zero-weight/center basis keys, correct weight selection and total dimensions. Export both sparse rational maps center-forward.csv and center-inverse.csv with the same F4 map header

    n1,p1,q1,n2,p2,q2,n3,p3,q3,tn1,tn2,tn3,r1,r2,r3,ell,R,A,num,den

and strict lex raw-label/total-label keys. Values follow the same orientation as F4; the inverse is the value expansion in raw basis with the same canonical pair index order. Compare to the independently derived cap-two exact binomial map before relying on transformed rows.

For each pair of fixed a,c rim spins, build the necessary nonshared n2-integrated partials for a,c ancestor selectors whose combined weight can be canceled by some b selector with b<=2. Retain and reuse these partials across b=0,1,2 fixed label blocks. For a given a,b,c triple, generate all qualifying zero-weight ancestor rows by looping a-entry,c-entry,b-entry, each original (p,q) in lex order, skipping exactly the nonzero-total-weight tuples. For each row, the E0/F3/F2 generator checks its fixed rim labels, shared degree, nonshared integration and real raw coefficient convention. Apply E1's single common output projection to produce raw PH. Stream both raw H and PH row tables. Then apply the exact cap-two F4 total-forward transform to each raw row and accumulate H and PH in the permitted total-center keys for this same fixed original label triple. The transform is linear and commutes with the common output projection. Export each allowed center key even if its result is zero (in the row stats). Each fixed label block contains exactly as many raw zero rows as center multiplicity rows, and the total is verified to be 630 for both.

The fixed spin blocks are all 27, ordered a-spin,c-spin,b-spin to allow partial reuse. This is a host capacity attempt, not a registered count of sparse coefficients or a prediction of wall time. It retains per-(a,c) exact partials and the current fixed-label center coefficient accumulators, not the full open ancestor by output matrix. The entire true zero-row/center support and actual host Python-object capacity remain to be measured.

## Exact files and canonical indexing

Create one new output directory. The global manifest fields are:

- basis, pairing, cap, shared_cap, y, g, projected, projected_labels, center_labels, multiplicities, raw_ancestor_order, center_order, block_order, block_manifests, rows, map_rows, map_sha256, regime, coefficients.
- center_labels is the exact globally sorted lex total-center-key list of length630. center_flat is its zero-based position.
- block_order records the prescribed a,c,b spin order as three-digit names abc (all27). block_manifests maps each name to the exact SHA-256 of its block manifest.

Each block abc has its own directory and complete block manifest with fields rim_labels, rows, sha256. Its six files are

- raw-H.csv and raw-PH.csv: header ancestor_flat,flat,re_num,re_den,im_num,im_den. ancestor_flat is the F3 global lex ancestor label index, written in F3 a-entry,c-entry,b-entry order after retaining exactly total weight zero. flat output key is the unchanged global H/compact PH indexing of F3/E2c.
- center-H.csv and center-PH.csv: header center_flat,flat,re_num,re_den,im_num,im_den. Write block's total center keys in increasing global center_flat and increasing output flat within each such key.
- raw-row-stats.csv: header a_p,a_q,c_p,c_q,b_p,b_q,ancestor_flat,partial_nonzeros,H_nonzeros,PH_nonzeros, same filtered raw ancestor order.
- center-row-stats.csv: header center_flat,H_nonzeros,PH_nonzeros, one row for every allowed block center key in sorted order.

Exact integer and reduced rational field conventions, omitted complex-zero entries, output shapes, orientation, and hash/row counts match the previous registrations. All raw and center row output tables preserve strict flat order within each row. Flush streamed raw rows, center rows and stats. A block only receives a complete manifest when all expected raw/center row coverage passes. No global complete manifest on a partial export.

## Independent controls before any pair contraction

The independent source freezes before acquisition. It must check the exact cap-two center map and both compositions on all630 zero-weight/center keys, with the binomial/dual formula independent of the primary. Verify all27 complete block manifests, exact hashes, coefficient grid, expected row counts, raw weight-zero selection and strict sparse keys. Independently apply its center-forward map to every sealed raw-zero block, reconstruct every center H and PH row in the global basis, and compare all exact coefficients. The raw data and transformed data must both be complete.

For the earlier fully open F3 blocks 000,111,212,222, filter their sealed raw H and PH by total ancestor weight zero and compare every zero-weight row/entry against the F6 raw export, not just their counts. This is an independent fixed-source regression on complete previously checked open coefficient tables.

A further exact torus-selection control is registered using the already independently checked complete F3 block222. Let \(u_j=(1-t_j^2+2it_j)/(1+t_j^2)\) with \(t_j=j/60\), j=0,...,6. Conjugate ancestors by the corresponding diagonal SU(2) element, while leaving all g and output coefficient indices fixed. Its ordinary phase is \(\lambda_j=u_j^2\), with distinct rational cosines \(c_j=\Re\lambda_j\). Use the exact real Lagrange/arcsine weights of the torus projection note cc7168e84 (degree D=6), combining positive and negative angles symmetrically; identity needs one value. Verify independently for each integer m=-6,...,6 that the weighted symmetric phase average is exactly \(1_{m=0}\). On the independently checked complete open block222, evaluate the independent ancestor spin-matrix weights at the fixed E2c rational x, use its exact phase characters to form the 13-node weighted full-ancestor conjugation projection, and compare the resulting exact H/PH output arrays to the direct F6 zero-row evaluation at the same x. This uses actual complete open data but does not require thirteen regenerations of the underlying open coefficients. An additional independent fixed-ancestor-only generator torus comparison on a new block can be separately registered. No claim that these controls alone establish every higher-spin open polynomial or a uniform physical sign.

## Resource and scope

One niced desktop CPU invocation for all27 blocks, wall cap 300 s, 512 MiB virtual-memory cap, fresh ym-mon and private claim/release. No GPU, no moment pair contraction, no oracle values. The independent verifier has separate frozen bounded CPU limits. Source and independent adapter must both freeze and PI dispatch before acquisition. Command from the evidence folder:

    python3 -B export_zero_weight_cap2.py NEW_OUTPUT_DIRECTORY

Record actual elapsed/RSS and exact file/block/count seals. Preserve partial files and no silent resume or retries after a failure. A successful result establishes the complete raw-zero and total-center cap-two host generation capacity and the exact center-transform control. The 96,068 same-color pair matrix entries per second moment, direct projection/multiplication map to the 1359 invariant Fourier output keys, exact modular coefficient clearing, full independent all-ancestor polynomial audit and physical signed domain proof remain separate future registrations.
