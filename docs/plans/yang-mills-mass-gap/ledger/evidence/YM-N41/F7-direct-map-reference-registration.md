# F7 independent direct original-entry product map

Prospective freeze based on registration aaed148e3 and F7 paper
e1e1d774a. No primary factorized-map implementation or generated map
has been examined. No physical coefficients, H data or private
reference are needed.

The reader reuses the previously frozen and independently tested direct
binomial columns and actual metric duals from F1 dc14b5734 and F4r
689c46029 (verified independent result 5712d8bb8). The two exact prior
source files are included unchanged as dependencies. Only the pure
algebra functions of these dependencies are called. The reference
construction first generates the 125-by-125 raw/total value maps
and both exact inverse identities, and then checks the 691 sparse
entries per map, 45 center keys with multiplicities 15,21,8,1, and
99 admissible invariant Fourier output keys.

For all 731 ordered logical same-R center pairs, expand both total
center functions through the direct independently generated raw
matrix-entry inverse map. Every original entry product is fused
using its direct complete magnetic binomial product and local
color-forward maps, followed by the target singlet column. The
individual raw-entry pair image is cached to avoid repeating the
identical direct computation. Sum the products with their raw
expansion coefficients, then multiply each result by R+1 once.
The calculation never forms the reduced local scalar or cached pure
color network of the F7 primary. The missing sparse image entries
are exact zero. Ordered pair reversal must preserve the image;
all ordered pairs are independently calculated. Verify all 15
R=0 linear invariant keys by explicit original-entry expansion
and target Fourier extraction.

The odd orientation control from the primary registration uses

    left=(1,1,0,2,2,0,2,2,1)
    right=(0,0,1,0,0,2,0,2,1)
    target=(1,1,1,2,2,2).

The coefficient must be nonzero. As a separate dimension-factor
mutation check, sum the full coefficient-side magnetic lift for this
same pair over (A,R-A) with weights
(-1)^(A-R/2) binom(R,R/2)/binom(R,A).
Its complete projected Fourier image must equal (R+1) times the
direct center image, and must differ from the unweighted direct
center image.

The independent reader writes pair-to-fourier.csv with the precisely
registered primary header

    l_n1,l_n2,l_n3,l_r1,l_r2,l_r3,l_ell,l_R,l_A,r_n1,r_n2,r_n3,r_r1,r_r2,r_r3,r_ell,r_R,r_A,j1,j2,j3,R1,R2,R3,num,den

and identical deterministic order: R ascending, left and right
center keys lexicographic within R, output Fourier keys lexicographic.
All nonzero exact rationals use reduced numerators and positive
denominators. Every other one of 731*99=72369 logical coefficients is
zero. The independent manifest records dimensions, support counts,
linear and full magnetic controls, mutation decision, actual odd
coefficient, cache statistics and exact CSV hash. No separate reduced
local scalar table is needed for this reference.

After both sources freeze and PI dispatch, one niced desktop CPU,
180 s wall, 512 MiB virtual memory, fresh ym-mon and claim/release:

    python3 -B f7_direct_map_reference.py NEW_MAP_DIRECTORY

Seal the output and compare the complete canonical map CSV to the
independently sealed F7 factorized output (every logical entry,
including missing zeros). A mismatch, failure, timeout or incomplete
comparison is unresolved. Preserve partial output and resource
receipts; no retry without a prospective amendment. No GPU, no
physical contraction, no cap-two run. Agreement verifies this
representation identity at cap one, with independent implementations
within the Codex model family.
