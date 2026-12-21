# Cap-two reduced center-pair independent prospective sample and generic CRT preflight

The complete cap-two center export F6 e44fdb1469 is sealed at manifest SHA c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29 and its independent exact accumulation receipt is at 2c4c1b723. Use the ordinary cap-two grid20 reference bundle E2c manifest SHA eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4 and its exact Wy, G, W0, my, mg maps. The new source uses the prior independent F6 parser and does not read the primary pair source or any physical pair result.

## Prospective whole-input support and charge check

Check the two exact manifest hashes and all F6 physical block file hashes, raw/center counts, exact labels and output indices. At every raw-zero and every center H entry require the sum of the four output matrix weights (p−q in Y12,Y13,Y23,g) is exactly zero. At every compact PH entry require g weight zero, as the three-Y common projection is invariant. The simultaneous conjugation identity in F4 implies these restrictions for the exact center-ancestor coefficients. Verify the exact opposite magnetic weight in every nonzero Wy/G bilinear coefficient and diagonal weight-zero means. Check symmetry of the three Grams. Retain every allowed cross-n and compact multiplicity coefficient. No separate color average on each of the three Y is used.

Independently compute the actual mean for every center row under the supplied my and mg with their correct single column-to-row transposition convention. Require the 531 nontrivial total-color means vanish exactly; emit all 99 R=0 means with canonical F4 reduced-mean.csv schema. No claim of independent H construction in the 23 F6 sectors beyond the prior F3 complete-block checks.

## Frozen exact sample keys and evaluation

For each twice-total-color R=0,2,4,6,8,10,12, take the globally lexicographic center labels in that color. Retain first and last diagonals, the first-last off-diagonal when it exists, the first lexicographic upper pair with unequal original rim triple (n1,n2,n3), and the first lexicographic upper pair with equal original rim triple but distinct total-coupling labels. Deduplicate. There are exactly five distinct pairs for each of R=0,2,4,6,8,10 and one for singleton R=12. Thus 31 selected pairs and 155 pair moment sample rows. The selection depends only on the representation labels, with no inspection of any moment values. Mixed original labels and different intermediate channels are actual requested controls.

Compute exact Z,U,V,U0,V0 entries for these pairs. Z first contracts the three Y mean axes then the shared g Gram. U first contracts g means then three Y Grams. V uses the full four-axis bilinear pairing. U0 and V0 use the compact common-Y PH rows and W0 with the shared mean/Gram. All five contractions are bilinear, not sesquilinear. Independently reverse every selected off-diagonal pair and require the exact same rational value. These sample checks use the actual sealed center rows but do not independently generate them or assert the complete reduced pair matrix.

Use exact integer scaling of each supplied array by its global denominator lcm. Apply sparse right-axis maps while retaining only those finalized axis prefixes that also occur in the left support: once an axis is transformed later axes cannot change that prefix. This is exact support pruning, not numerical truncation. Dot the result with the left integers and divide by the exact scalar clearing. Emit sample-pairs.csv in the full existing F4 field convention (moment,left nine total key,right nine total key,re_num,re_den,im_num,im_den) restricted to the preselected upper keys, ordered moment Z,U,V,U0,V0, R then left/right lexicographic. Include zeros and require reduced rational components. A paired primary source can compare its all-entry outputs on precisely these keys. Complete matrix comparison is a separate later registration.

## Generic pair-only denominator and prime budget

Scan all sealed center H and PH rows and exact maps to obtain denominator lcms \(d_H,d_{PH},d_W,d_G,d_0,d_y,d_g\). Let \(h,\phi\) be the maximum row L1 component norm in center H/PH, \(w,g,w_0\) the maximum column component sum norm of Wy,G,W0, and \(m_y,m_g\) the maximum magnitude of the two mean row maps. Each bilinear form is bounded in component magnitude by the product of its two L1 input-row norms and the induced column sum norms of its axis maps (absolute real/imaginary component sum, reducing here to absolute values). The mean uses the L1 input norm and three mean row norms of Y, once of g.

The six exact scalar clearings, in order M,Z,U,V,U0,V0, are
\[
 d_Hd_y^3d_g,\quad d_H^2d_y^6d_G,\quad
 d_H^2d_g^2d_W^3,\quad d_H^2d_W^3d_G,\quad
 d_{PH}^2d_g^2d_0,\quad d_{PH}^2d_0d_G.
\]
Replacing each denominator by the corresponding row/map norm gives a true rational upper bound on every entry of that moment, in every R group, irrespective of whether the sampled entries are representative. Let D be the lcm of the six clearings and B the ceiling of D times the largest rational component bound. Use the first descending odd primes from 2^31−1 strictly above 2^30, excluding all input denominators and D, with exact prime-divisibility checks by a small independent Eratosthenes sieve, until the product strictly exceeds 2B. All exact per-array denominators, clearings, component norms and bounds, prime list, and strict CRT margin are emitted in preflight.json and are properties of the sealed arrays. They can be compared against a matched generic pair-only primary preflight. A later Fourier-product map can require additional denominators and a different CRT range. Its budget cannot be inferred from this one.

## Full modular independent CPU comparison plan

Once pairs and a fixed prime inventory are registered, an independent full sparse CPU verifier can avoid evaluating a dense 630-by-630 bilinear matrix. For each R group and each of its right rows, transform the right sparse tensor by the same exact local Gram maps in modular arithmetic, retaining all relevant output keys from the same-R row supports. Use an independently built inverted index from each output basis key to its nonzero left row entries. Accumulate the right transformed value times each matching left entry into its coefficient in that same-R column. Repeat for the four-axis H and two-axis PH pairings and their mean-reduced analogs. All 96,068 logical same-R entries per moment can be emitted, including zeros, with fixed prime and key order. M has its 99 invariant entries. All operations are bilinear. Each 31-bit residue product fits within 64 bits and is reduced before accumulation or bounded-block summation. One prime at a time and one color/right-row tile permits host memory roughly the sparse arrays and transformed right-row scratch, rather than a full dense product of every ancestor and all output indices. No runtime or prime-sweep count is inferred from this observation. Register actual source, memory, prime order, comparison keys and a bounded execution partition before any full modular acquisition. Independent sample equality alone cannot verify a full table.

## Execution

One niced desktop CPU, 300 s wall and 512 MiB virtual-memory cap, fresh monitor and private claim/release. Only after the primary pair owner freezes equivalent fixture keys, denominator grid, and the independent source, and the coordinator dispatches:

    python3 -B cap2_center_pair_independent.py F6_BUNDLE E2C_BUNDLE NEW_DIR

No GPU here. The three outputs are reduced-mean.csv, sample-pairs.csv and preflight.json. Require all 630 support/mean controls, exact 99 means, 155 selected pair values and reversals, complete source hashes and successful exact budget. Preserve the output and failed logs, do not rerun or extend sample or prime count in response to data. The sparse exact samples and structural support validation do not certify the full same-color matrix, 1359 moment polynomials, omitted-tail signed targets, or a continuum result.
