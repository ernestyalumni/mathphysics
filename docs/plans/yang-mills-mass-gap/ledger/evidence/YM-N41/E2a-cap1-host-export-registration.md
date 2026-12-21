# N41 E2a prospective exact cap-one host exporter

The recoupled sparse H and compact common-singlet projection
passed E1a against the complete independently verified D0b
reference. The independent E2 modular axis consumer is
being separately validated. This registration provides
their first exact physical host bundle at cap one.
No execution until independent CPU consumer/verification
source freezes and PI authorization. No GPU or cap-two
acquisition is authorized here.

Source: export_common_frame_host.py using E1a validated
host generator and E0 rational recouplings unchanged.
The source also contains a cap-two preparation path but
this registration permits CAP=1 only. The exact physical
coefficient grid at cap one must reproduce all nine
rounded coefficients from the sealed D0c table, using
positive Bessel series and lower grid as before.

## 1. Fixed exact bundle

K=1 and shared-cap=4. Full 12-13-23 corner, fixture
rational: x12=(1,2,2,4)/5, x13=(2,1,-4,2)/5,
x23=(2,-4,2,1)/5. Temporal and magnetic central
coefficients equal the D0c physical 20-decimal
lower grid through n=8. No coefficient or
coordinate tuning. The expected six raw moment
values are the D0c-primary.csv fields
K=1, regime physical, subset 12-13-23,
fixture rational, with all six moment names.
This existing independently validated result is
a fixed regression oracle, not a new blind fixture.

Forward basis B(K)=sum_(n<=K)(n+1)^2, lex (n,i,j).
The H array is indexed (Y12,Y13,Y23,g), row-major,
g fastest, with respective dimensions 5,5,5,55.
Its exact Gaussian-rational sparse entries have
flat index ((i*5+j)*5+k)*55+l.
Compact PH labels are all lex
(n1,n2,n3,R1,R2,R3), 0<=ni<=1,
Ri=0,2,...,2ni with admissible color triangle.
Their number is 15. The PH array flat index
is compact_row*55+g_index.

Map Wy is the bilinear central output Gram on
the forward basis (5 by 5), G the bilinear
shared frame Gram on the basis through spin
four (55 by 55), and W0 the projected magnetic
Gram on the fifteen compact invariant labels.
There is one shared Wy, my for all three Y
axes since their law is identical. Vectors
my and mg are central means as columns,
of shape 5x1 and 55x1 respectively. No
conjugation of H coefficients is inserted.

The compact projection basis functions are
F_(n,R)=sum_A J_A product_i f^(n_i)_(R_i,A_i),
where the E1 color basis f and dual singlet J
are exact rational functions of the E0 symmetric
power forward basis. The compressed H coefficient
equals sum_A h_A I_A. For two projected labels
(n,R) and (m,S), their Gram W0 vanishes unless
all Ri=Si. This follows from the single-chord
central magnetic invariance. The local color
pair also vanishes unless its weights sum to Ri.
Consequently compute

    W0[(n,R),(m,R)] =
      sum_A J_A J_(R-A)
         product_i E_lambda f^(n_i)_(R_i,A_i)
                          f^(m_i)_(R_i,R_i-A_i).

Each local bilinear integral expands the E1
color inverse maps into E0 central pair
coefficients. The alternative expanded PH
path of E1a was validated, but this compact
projected Gram itself requires the independent
six-moment regression before use.

## 2. ABI files and seals

The exporter creates a new output directory.
No overwrites. Write the seven CSVs using the
coordinated E2 ABI:

- H.csv and PH.csv:
  flat,re_num,re_den,im_num,im_den.
- Wy.csv,G.csv,W0.csv,my.csv,mg.csv:
  row,col,re_num,re_den,im_num,im_den.

Keys are strictly increasing flat or (row,col).
Each component is a reduced exact rational with
signed decimal numerator and positive denominator.
Zero components are 0/1; omit exact complex zero
entries only. Map values are real in this basis.
manifest.json records basis='N41-E0-averaged-sym-forward',
pairing='bilinear', cap,shared_cap,y,g,projected,
the ordered projected_labels list, subset,fixture,
regime='physical-grid20', exact quaternion input_key
as rational-string arrays, all exact lower-grid
coefficients, nonzero_rows counts, and SHA-256 of
the seven CSVs. No private file paths are included.

The independent CPU consumer should verify every file
hash and key, all basis label dimensions and orientation
conventions, coefficient grid equality, and compute the
same six raw moment contractions from the exported
arrays. Require exact equality with the prior D0c
reference for all six. In particular U0,V0 from
the compact PH and W0 must reproduce the previous
expanded projection values. Check Gram symmetry and
the shapes/bounds of every index. The exact exporter
itself produces the bundle only, no scalar moments.
Coefficient offsets, denominators and CRT bounds for
later modular acquisition will be independently frozen
from these exact arrays, not selected by trial residues.

## 3. Bounded stage and predictions

Command: python3 -B export_common_frame_host.py 1 OUTPUT_DIR
One niced CPU, 300 s wall, 512 MiB virtual-memory cap,
fresh ym-mon and private claim/release. Only one fixed
acquisition after the independent CPU reader freezes.
Expected shapes y=5,g=55,projected=15; all coefficients
exactly regenerated. Six exact scalar contractions
must match D0c raw reference. Record all support
counts and byte-level seals. Preserve failure,
partial bundle and log. No new scope after timeout.

Cap two remains a separate registration with the same
ABI. The source's ability to accept CAP=2 does not
prove its resource feasibility or authorize running it.
GPU consumption and signed CRT acquisition remain
separately registered stages with a priori CRT bound,
frozen prime list and independent validation.

## 4. Exact host bundle result

The exporter 4cc980ced, independent exact CPU consumer
b79df20e5, and independent modular packer 9b0d185b8
froze before the single registered export. It exited
zero in .54 seconds, max RSS 19192 KiB, with the
registered basis dimensions y=5, g=55, projected=15.
The nonzero row counts are H=771, PH=96, Wy=11,
G=517, W0=77, my=3, mg=15. The seven exact CSVs are
retained in the private archive, totaling 511033 bytes.
The public receipt E2a-host-manifest.json is the
original byte-identical manifest with SHA-256

    10fe05e1dd5a9957a92141aa41f47b027b688d0c0b00a7c2834900086735c86f

and every file seal, exact coefficient string,
projected basis label and shape. No source or parameter
changes. The independent exact CPU reader, executed
locally by the PI, passed the full manifest, shape,
grid, Gram and file hash checks and recovered all
six D0c physical rational reference moments exactly
from these sparse arrays. The other modular consumer
author also reported a deterministic duplicate export
with identical manifest. CPU released. This validates
the exact cap-one sparse PH/W0 compact Gram ABI, not
the actual modular GPU computation. The E2b packer
preflight is separately registered, with no GPU
production authorization here. Cap two remains a
separate execution scope.
