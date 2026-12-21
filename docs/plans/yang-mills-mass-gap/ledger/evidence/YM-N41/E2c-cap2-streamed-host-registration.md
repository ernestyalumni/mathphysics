# N41 E2c prospective capacity-first complete cap-two host export

The restricted cap-two one/two-rim formal moment control
has passed independently, and the physical cap-one exact
host bundle has independently reproduced all six scalar
reference values. The next host step is a single fixed
full-three-rim cap-two physical rational-input bundle,
streamed through its 27 disjoint label blocks. This is a
capacity-first source and design, with no dense CPU moment
contraction, no GPU run and no uniform sign. Do not acquire
until PI authorization and a separately frozen independent
full cap-two reference/verification reader.

The original cap-one host exporter is unchanged. The new
source export_common_frame_cap2_streamed.py uses its exact
local basis, Gram/mean and manifest ABI routines, and the
validated E0/E1 sparse spin recoupling engine. The larger
cap-two H construction is streamed by fixed rim spin label,
not by discarding any intermediate representation labels.

## 1. Immutable physical fixture and dimensions

K=2; full three rims 12-13-23.
Fixture rational:
x12=(1,2,2,4)/5, x13=(2,1,-4,2)/5,
x23=(2,-4,2,1)/5. This is the same row as the
previous cap-one host export. Beta_t=beta_s=11949/5000.
Use the positive Bessel interval and floor-to-20-decimal
coefficient rule of D0c, for indices n=0,...,16
(shared degree 8K). All widths <1e-20 and
0<=ctilde_n<=true c_n<=ctilde_n+2e-20.
Coefficient rounding and omitted-spin errors remain
separate from this exact rational capacity output.

Forward basis B(K)=sum_(n=0)^K (n+1)^2.
Y axes each have size 14 and g shared basis
size 285 (spin labels through 8). Compact projected
basis size is exactly 99. Indeed the local color
spins 0,2,4 occur in 3,2,1 rim representations,
respectively. The three-color triangle count weighted
by these multiplicities is 72 with at least one
color zero (27 all zero, 36 one zero and two twos,
9 one zero and two fours), and 27 with all nonzero
(8+12+6+1). The compact labels use the same lex
(n1,n2,n3,R1,R2,R3) order as the cap-one ABI.

## 2. Capacity-first label blocks

For each fixed rim a,b,c in {0,1,2}, build the
single-label trace contribution—not the sum over
all spins—using the forward symmetric-power
matrix entries and their exact inverse maps.
Include its electric coefficient
(a+1)(b+1)(c+1) alpha_a^2 alpha_b^2 alpha_c^2 once.
Precompute each one-rim trace separately per label.

Process (a,c) pairs in lex order. Multiply the
12 label-a trace and 23 label-c trace, eliminate
n2 once using E0 central product pair, and retain
that single partial while looping b=0,1,2 for the
13 factor and n3 elimination. Each completed H
block has fixed rim labels (a,b,c); its four g
factors are recoupled through every intermediate
channel and final spin <=a+b+2c. The compact
common-color projection is linear and preserves
the three rim labels, so it can be computed on
each block independently. All 27 label triples
are retained, including constant zero-spin cases.

Write one sorted sparse H chunk and PH chunk per
label triple. Header flat,re_num,re_den,im_num,im_den,
as in E2a. The global flat index uses the exact
forward (n,i,j) lex axes, g-fastest, for H, and
the exact compact label index, g-fastest for PH.
Each block has distinct rim labels, hence disjoint
global flat keys. Check the actual labels while
constructing and projecting the block. Keep all
chunk files, and k-way merge their sorted rows to
final H.csv and PH.csv. The merged keys must be
strictly increasing and counts must equal the sum
of all chunk row counts. No floating arithmetic,
interpolation, or coefficient truncation in this
streaming step. Retain block-stats.csv with actual
n2 partial count and H/PH count for each of the
27 labels in order a,c then b. Clear the large
matrix-entry product caches between chunks; do not
clear or truncate mathematical channel data.

Output Wy,G,W0,my,mg via the verified rational
cap-one host ABI map formulas at the new dimensions.
All three Y axes again use the same local Wy,my.
Use the compact singlet Gram (only matching local
color triples can pair), not a dense complete
Y-product Gram. Clear transient E0 coefficient
caches between map production stages. The expected
dense full H upper dimension is 782040 entries;
this exporter never allocates that combined dense
array. Per-block H upper is 207765 entries before
sparsity. Peak exact Python object memory and
runtime remain unmeasured. The native compact
PH upper size is 99*285=28215.

## 3. Exact bundle schema and independent checks

The output directory must be new. It contains the
same seven sparse Gaussian-rational CSV files and
manifest.json keys defined in E2a-cap1-host-export-
registration.md. Bundle shape fields must be
cap=2,shared_cap=8,y=14,g=285,projected=99. Input
key is the exact full rational row above.
All complex components are reduced rationals,
zeros 0/1, exact complex-zero entries omitted.
Strictly increasing flat keys or (row,col)
matrix keys. Wy 14x14, G 285x285, W0 99x99,
my 14x1, mg 285x1. The manifest records the seven
final file hashes, exact rounded coefficients,
basis and all nonzero counts. The block-stats
file and original chunks are separate capacity
receipts, not additional ABI arrays.

Before trusting the physical cap-two moments,
independent verification must check the manifest,
coefficient grid through16, exact basis/label
order, every final file hash and shape, no duplicate
or out-of-range keys, each local Gram symmetry,
and the disjoint label-block counts. The independent
full cap-two reader must produce all six raw moments
at the same rational fixture independently of
the host exporter, using separately constructed
matrix or Cartesian local tensors with actual
shared-frame and common-rotation laws. After the
host bundle seals, a separate exact CPU or modular
axis consumer can evaluate its six raw moments
and compare those to that independent reference.
Merely reading the same H/PH coefficient arrays
with another consumer verifies contraction only,
not independent higher-spin H assembly. The
earlier restricted cap-two formal/Haar tables and
physical cap-one host receipt are separate controls.

Predictions: all 27 blocks and two disjoint
merges complete with positive total H and PH
counts, dimensions14,285,99 and all exact
grid/hash/key/symmetry checks. No predicted
occupancy or raw moment values. No sign test
or physical all-spin inference. A capacity
timeout or allocation failure remains
UNRESOLVED; preserve all available chunks,
stats, output and log.

Command:
python3 -B export_common_frame_cap2_streamed.py NEW_OUTPUT_DIRECTORY

One niced CPU, 300-second wall cap, 512 MiB
virtual-address limit, fresh ym-mon and private
claim/release, mounted Expansion drive.
Do not retry or extend after a failure absent
new registration and independent freeze.
Do not run until primary and independent
sources and input keys are frozen, with PI dispatch.
The eventual cap-two modular signed CRT
contraction needs its own exact consumer
validation, a priori denominator/numerator
bound and frozen prime set before GPU use.
