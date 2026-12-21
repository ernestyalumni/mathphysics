# N41F3 prospective cap-two open-ancestor complete-block capacity pilot

## Scope

The complete direct cap-one ancestor Fourier regression (F2 final f22b1d62f, independent comparison 151110474) passed all 594 chart coefficients. The ordinary physical cap-two host bundle and independent full-cap-two six-moment CUDA/Cartesian comparison also passed on one rational ancestor (E2d final 3283e9b17). This next capacity pilot opens the ancestor spin matrix entries at cap two, generating complete selected fixed-rim label blocks of H and their exact common-color PH coefficients. It does not generate the raw moment pair matrices, compute any six physical moments, extract the cap-two 1359 coefficient polynomials, or run a GPU.

Source export_open_ancestor_cap2.py reuses the validated F2 open trace and nonshared integration functions, E0 product maps and E1 compact projection. Fixed label blocks and output indexing use the existing physical cap-two E2c-host geometry. The true cap-two grid20 coefficients through n=16 remain unchanged. The previously sealed higher-grid coefficient table SHA-256 e6945ff9884915f324c0b9ad0ad3be97510bf51c1d02398c28462f9a74672897 and E2c-host manifest eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4 are the fixed independent coefficient and re-evaluation references.

## Fixed blocks and stream order

Four complete fixed rim-spin triples, in the order listed below, with all possible ancestor matrix-entry selectors (one row per complete open ancestor key):

| Block | Meaning | Number of ancestor rows |
|---|---|---:|
| 000 | constant | 1 |
| 111 | full fundamental block, prior cap-one overlap | 64 |
| 212 | mixed higher-spin block with shared degree through 7 | 324 |
| 222 | maximal cap-two block with shared degree through 8 | 729 |

For each fixed triple (a,b,c), precompute the per-rim trace tables with exactly one open ancestor entry (n,p,q) and electric rim factor \((n+1)\alpha_n^2\). Their associated group coefficient maps retain all inverse orientations and actual shared-frame recoupling. For each a-entry and c-entry in lex (p,q) order, form the n2-integrated nonshared partial once. Loop all b-entries in lex order to integrate n3. Each complete row is a sparse H coefficient polynomial labeled by the entire ancestor triple; it must have the same three fixed output rim labels, no nonshared frame remaining, and g spin at most a+b+2c. Apply E1's whole three-output common color projection, giving the compact PH row without introducing separate rotations. Stream both rows immediately. The partial is reused across the nine or fewer b-entries. Every row is recorded even if it has no H/PH support; no row may be omitted after inspecting coefficients.

This is an exact host capacity test; the actual count of nonzero coefficients, host RSS, partial support, output size and per-block runtime are intentionally unknown. One full open row has at most \(d_{\mathbf n} B(4K) \le729\cdot285=207{,}765\) possible H entries before sparsity. The prototype never forms the dense full open-ancestor-by-output matrix. It holds only the current (a,c) partial, one complete b-row H, its compact PH, and the reusable local maps. The exact Python-object memory remains unmeasured; enforce the resource cap and preserve partial rows rather than assuming it fits.

## Exact sparse interchange and seals

One new directory per block. The global lex base \((n,p,q),\,0\le n\le2\) has y=14 as before; g=285 and the exact global compact projected label list has 99 entries. The ancestor_flat uses this same 14-element base for each of the three ancestors,
\[
 {\tt ancestor\_flat}=((a_{\rm flat}\cdot14+b_{\rm flat})\cdot14+c_{\rm flat}).
\]
H and PH output flat keys use exactly the earlier E2c-host indexing (H Y1,Y2,Y3,g with g fastest; PH compact label,g). H-open.csv and PH-open.csv each have header

    ancestor_flat,flat,re_num,re_den,im_num,im_den

with positive denominators, reduced decimal Gaussian-rational fractions (zero represented by 0/1, exact complex zero rows omitted). Raw open matrix-entry coefficients are real rational. Ancestor order is deliberately a-entry, c-entry, b-entry, each pair by increasing p,q, rather than increasing ancestor_flat. Within each ancestor row the flat output key is strictly increasing. This explicit ordering allows one retained partial and streaming without a large external sort. The independent verifier can check unique complete ordered coverage from the row receipt, and consumers can decode ancestor_flat using the same global basis.

row-stats.csv has header

    a_p,a_q,c_p,c_q,b_p,b_q,ancestor_flat,partial_nonzeros,H_nonzeros,PH_nonzeros

in the exact same prescribed ancestor order. Both outputs and their row receipt flush after each completed ancestor row, including zero-support rows. The final manifest includes basis/pairing, cap and shared cap, dimensions, full projected-label list, fixed rim_labels, ancestor shape/order, regime, the complete explicit grid20 coefficient list, three file counts/hashes and the maximum H/PH support per ancestor. A completed block must have exactly the registered number of rows and nonzero total H and PH. A timeout or memory failure leaves the partial files and no false complete manifest.

## Independent checks

Freeze a separate reader before primary acquisition. For every completed selected block, check all file hashes, coefficient-grid equality, exact label/index dimensions, row coverage/order and support counts, canonical fractions and the real open-coefficient convention. Re-evaluate the full open H/PH block at the already sealed E2c-host rational physical ancestor \(x_{12}=(1,2,2,4)/5\), \(x_{13}=(2,1,-4,2)/5\), \(x_{23}=(2,-4,2,1)/5\) by independently evaluating the three fixed ancestor spin matrices, multiplying every open row by the product of its three corresponding matrix entries, and accumulating exact Gaussian rational values. Require exact coefficient equality with the earlier sealed per-label H-abc.csv and PH-abc.csv E2c-host chunks (not merely the six scalar moments). This is a known-target linear re-evaluation control for the complete block.

Additionally the independent source should directly compute selected matrix-unit ancestor coefficients using an independent Cartesian/local-polynomial expression, with separately frozen g,Y probes, and compare exact H row values; also construct the exact PH row projection from the sealed H row by an independent rational color/singlet procedure. Proposed fixed selector rows, in original rim order (a,b,c), are:

- 000: (0,0),(0,0),(0,0).
- 111: (0,0),(0,1),(1,0).
- 212: (0,2),(1,0),(2,1).
- 222: (0,0),(1,2),(2,0), and (2,1),(0,2),(1,1).

The independent registration fixes its exact flat and noncentral rational g,Y probes and the direct polynomial/source details before primary output. These check actual higher-spin ancestor selection and common projection in a second representation, while the block re-evaluation checks every open coefficient's combined contribution at the fixed x. Neither finite probe checks nor one-point re-evaluation alone is a full independent proof of every open H polynomial. This is deliberately a bounded capacity and assembly control before the later full direct Fourier comparison.

## Resource limits and decision

No GPU, no physical moment calculation, no new coefficient precision, no further label blocks. Each listed complete block is a separate one-time CPU invocation, one niced desktop CPU, 300 s wall cap and 512 MiB virtual-memory cap. Run in listed order with a fresh ym-mon sample, claim/release per block, and PI dispatch only after primary and independent control sources freeze. The independent verifier uses its own prospective bounded CPU resource limits. Preserve failures and remaining blocks are not silently enlarged or retried.

From the evidence directory, the primary command per block is

    python3 -B export_open_ancestor_cap2.py BLOCK NEW_OUTPUT_DIRECTORY

Record exact block source/grid identities, row/file hashes, elapsed/RSS and per-row/block occupancy. If all controls pass, this gives actual open-H generation capacity evidence for selected complete cap-two sectors and prepares the tile-pair GPU contraction design. Extrapolation to all 27 complete sectors, its two-replica Fourier cost and the uniform sign proof remain separate registrations.
