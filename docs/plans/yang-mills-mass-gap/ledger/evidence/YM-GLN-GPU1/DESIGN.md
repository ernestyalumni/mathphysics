# YM-GLN-GPU1 arithmetic Gauss projection

Before launch, register the compact quaternion character test
motivated by constantterm/gln 9924a353b and the separate
Lubotzky–Phillips–Sarnak p=5 rotation theorem. The six unit
quaternions are (1 plus or minus 2i)/sqrt(5) and the j and k
pairs. Their symmetric lift includes both central signs.
Let M_l be the average in degree l and r=sqrt(5)/3.

CUDA FP64 constructs the six symmetric powers recursively in
the normalized basis for l=0 through 128. Centered even blocks
must have Hermiticity defect <=2e-11 and norm <=r+2e-11. The
trivial block is 1 and odd lifted blocks are zero. Omitting the
central sign gives degree-one norm 1/sqrt(5)>0.4. Replacing
the rotations by identity must fail the centered norm test.
An independent CPU oracle enumerates words of lengths 1,2,3
in integer quaternions and evaluates Chebyshev characters.
Compare normalized trace powers through degree 48, absolute
error <=2e-10.

Use the one-site, three-loop electric SU(2) transfer with
zero spatial magnetic coupling. Degree k has conjugation
representation V_0+...+V_k and link center sign (-1)^k.
Retain k<=8 and test all eight center sectors. Periods are
h=1,2,4,6,12, walk exponents 2,4,6 per transfer, and electric
couplings 3/16,1/4,11949/5000. Check exact representation
dimensions and 0 <= smooth minus Haar <= r^(2walk*h) times
(raw minus Haar), with walk=1,2,3. Include a factorial
all-spin tail and reject a planted missing sector. This
self-link electric control does not use the separate
interacting spatial seam lemma for sides at least two.

Run on the idle RTX 3060 with less than 64 MiB GPU buffers,
no random input or tuning after seeing output. Store generated
data on Expansion. The CPU oracle and exact tail are separate
from FP64 CUDA. New reduction remains subject to a separate
model-family check before it is used as independent evidence.
