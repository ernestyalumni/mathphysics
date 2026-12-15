# YM-R511. Nested ordinary and fixed-coarse Wilson covariance pilot

## Scope and sampler

Sample the ordinary periodic untwisted SU(2) Wilson law on a fine
\(4^4\) torus, with direction zero as time. Cell 0 uses \(\beta=0\)
and cell 1 uses \(\beta=8\). Each cell has four fresh outer chains.
Replicas 0 and 1 run on the desktop and replicas 2 and 3 on the
laptop. Burn 4096 composite updates and sample 64 outer contexts
at stride 32, with one full stride before the first context. A
composite update is one native heat bath and two overrelaxations.
Cycle through link directions and transverse parity, and verify
that each class meets each plaquette at most once. The ordinary
class lists include every link.

The outer seed is
\(9511000000+100000\,\mathrm{CELL}+10000\,\mathrm{REPLICA}\).
Even outer replicas start from independent Haar on all links
and odd replicas from identity. For Haar initialization, seed
MT19937-64 with the chain seed XOR `0xa83cf6d1d03576e9`.
Native sweep counters start at zero for each fresh trajectory.

For every outer context fix each site gauge to the ordered
outer-link transport \(g_x\) from the even cell root to \(x\)
along the first-parity forest. The parent of a nonroot site
removes its lowest set parity bit. Each root gauge is identity.
The transformed link is \(U'_{xy}=g_x U_{xy}g_y^{-1}\).
In the rooted coordinates all 240 forest links are identity
and the 64 straight coarse products \(W\) are on their fixed
prescribed second halves. Check every fixed half against the
direct straight product of the two original links. The rooted
conditional update class lists contain the 720 remaining free
links. This realizes conditioning on the exact full straight
coarse configuration \(W\).

Run two conditional chains for each \(W\), both at the outer
cell's \(\beta\) and retaining the very same prescribed links.
Both starts set their fixed links to the rooted outer values.
Branch A sets all free links to identity and branch B draws all
free links independently from Haar. Neither branch start uses
any outer free-link values. Use two distinct inner seeds
\(s_\mathrm{outer}+1000+4\,\mathrm{CONTEXT}+\mathrm{BRANCH}\),
with branch 0 for A and 1 for B. The hot seed tag is the same
as for the outer hot start. Retain one frame per branch after
256 composites from its fresh start (early) and another after
512 total composites (late). Continue the same branch between
its early and late frame. Conditional independence in the
target identity refers to two equilibrium draws given \(W\).
The distinct simulated branches use separate starts and
streams, and the finite lengths are checked descriptively.

## Marks and audit streams

At each even coarse root take the fine spatial plaquette in
directions 1 and 2. The mark is \(f=(1-\tau(U_P))/2\), where
\(P\) is the positively oriented plaquette and
\(\tau(U)=\operatorname{Re}\operatorname{tr}(U)/2\).
For the two-time test use \(g=f\) translated by two fine time
steps. Also report the contact case, with \(g=f\) at the same
root. In the rooted chart the other three links of a marked
plaquette are forest links, so its trace is also the scalar
part of the remaining marked link. The outer gauge change
preserves the original plaquette mark.

Each chain emits one ASCII header followed by binary64
little-endian payload.

```text
R511 CELL BETA REPLICA SEED L0 L1 L2 L3 BURN CONTEXTS STRIDE EARLY LATE NMARK NAUDIT
```

The fixed trailing fields are
`4 4 4 4 4096 64 32 256 512 16 3`.
Each context first emits five vectors of 16 doubles in order
`outer A256 B256 A512 B512`. Mark vector index is
\(t+2(x+2(y+2z))\) for coarse indices \(t,x,y,z\in\{0,1\}\).
The paired index is the same index at contact and that index
XOR 1 for the midpoint lag. Clip the plaquette scalar part
to \([-1,1]\) after checking the constituent finite unit
quaternions.

Only at outer contexts \(0,31,63\), append nine full-link
quaternion arrays in the following order.

```text
outer rooted_outer reference Astart Bstart A256 B256 A512 B512
```

For each full field, place the positive link direction fastest
within a site and the fine site index
\(v_0+4(v_1+4(v_2+4v_3))\) next. A quaternion has four
binary64 components, scalar first in the native plus-Pauli
convention. Field size is 32768 bytes. The reference field is
the R507 lift. Use identity on links within the same cell and
the appropriate \(W_{a(v),\mu}\) when the link crosses to the
next coarse cell. After the nine fields append four doubles
for \(U'_e(U^\circ_e)^{-1}\) at the free crossing link
\(e=(v=(1,1,0,0),\mu=0)\). The core payload is 925792 bytes
per chain and 7406336 bytes overall, excluding ASCII headers.

For every context check the ordinary and rooted mark equality,
all prescribed coarse values, and all branch fixed links and
finite unit norms. Require exact identity on the forest
in the exported representation. Numerical tolerance for
squared unit norm is \(10^{-10}\). On each audit independently
rebuild the rooted field from the original array and verify the
two starts, every fixed link, and every exported mark. Check
the reference plaquette word at every fine face. Its expected
word is the corresponding coarse plaquette if both face axes
cross a coarse-cell boundary (both parity bits at the base
are one). Its expected word is identity otherwise. Rebuild
the selected free-link relative quaternion from the rooted
and reference arrays. Require component differences of at
most \(2\cdot10^{-11}\) for the gauge, mark and reference
checks. This is a geometry check even when \(W\) has large
curvature.

## Reduction and decisions

Let angle brackets denote the mean over contexts and coarse
translations in a specified pool of chains. For each of the
two lags take the first and second mark from the listed
pair of indices, denoting them by subscripts \(f,g\).
Use the same centering convention within each pool and each
snapshot. For outer samples \(O\) and inner samples A and B,
form
\[
\begin{split}
C_\mathrm{outer}&=\langle O_f O_g\rangle-\langle O_f\rangle\langle O_g\rangle,\\
C_\mathrm{within}&=\tfrac12\langle(A_f-B_f)(A_g-B_g)\rangle,\\
C_\mathrm{between}&=\tfrac12\langle A_f B_g+B_f A_g\rangle
                   -\bar m_f\bar m_g,\qquad
                \bar m=\tfrac12(\langle A\rangle+\langle B\rangle),\\
C_\mathrm{total}&=C_\mathrm{within}+C_\mathrm{between}.
\end{split}
\]
Subscripts on \(\bar m\) refer to the two mark roles. At an
equilibrium conditional pair, the cross terms target the
product of the means at the same \(W\). Centering by sample
means and correlations between nearby outer contexts introduce
finite-sample errors. The identity
\(C_\mathrm{total}=\tfrac12\langle A_f A_g+B_f B_g\rangle
-\bar m_f\bar m_g\) is an algebraic check only. The statistical
closure compares \(C_\mathrm{total}\) with the separately
sampled \(C_\mathrm{outer}\). Compute A-only and B-only marginal
means and covariances separately to check the two initializations.

The two frozen readers must agree on their context-level
means, products and geometric audit values to absolute
\(2\cdot10^{-11}\). Report each full chain, each 32-context
half, and the equally weighted pooled counterparts, with
each early/late result separately. Use all 64 contexts.
The following gates are descriptive fixed thresholds.

- At \(\beta=0\), target one-half for every pooled mark mean
  with tolerance .015. Target \(1/16\) at contact for the
  outer covariance and both within and total estimates,
  with tolerance .012. Target zero for both between
  estimates at contact and every midpoint lag covariance,
  with tolerance .012. These targets follow from ordinary
  Haar disintegration into independent free links and the
  disjoint time planes.
- At either coupling, compare late inner averaged mean with
  the outer mean and late total covariance with the outer
  covariance at both lags. Require respective differences
  at most .018 and .012 in the pool, and .030 and .022
  within each chain.
- At either coupling, compare early with late within,
  between and total estimates at both lags and compare
  their averaged mark means. Require mean and covariance
  shifts at most .012 and .009 pooled, and .025 and .016
  for each chain.
- At either coupling, compare the two branch-specific means
  and marginal covariances, separately at early and late
  snapshots. Require differences at most .018 and .012
  pooled, and .035 and .022 within a chain.
- At either coupling, compare the two halves for all
  outer and branch-specific means and covariances and
  for all within, between and total estimates. At both
  snapshot times use tolerances .025 and .016 pooled,
  and .045 and .028 for each chain.
- At \(\beta=8\), predict the pooled outer mark mean is
  below .20 and late within contact exceeds .0003.
  The midpoint sign and decomposition magnitudes are
  exploratory.

Preserve all failed gates. The two covariance pieces, their
closure and all diagnostics concern one small finite periodic
box. The finite simulations give no equilibrium confidence
interval and do not test a uniform curvature or spectral
estimate.

## Seal

Verify the stock native update SHA-256
`08051dbb0d2b2fb5332aebd2e275748f37da4e0b653ec0a07e8f49aed58f4de0`
from `Rust/lattice-gauge/cuda/su2_update.cu` at master
`eda09aee`. Freeze the source, both readers, comparator and
executable digests before opening a data stream or claiming
either GPU. Plan a maximum five-minute fresh claim per GPU
with its four chains consecutive. Keep all raw records
privately and preserve the relative-name checksum receipt.
