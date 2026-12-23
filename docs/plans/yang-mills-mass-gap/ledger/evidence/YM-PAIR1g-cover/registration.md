# YM-PAIR1g cover geometry preregistration

**Source-only freeze.** This is an integer coordinate inventory
for the fixed rational cover, with no spectral or field-data
inputs. The mathematical covering design is frozen at
f827767cf6a3245db11d0145bb4d2c31edb11921 and the interpolation
source is d081ff1b865cdcbad08752b79ac0bb0535268a4d.
The companion generator must not execute until the independent
formula-only enumeration is frozen and the coordinated
geometry execution is dispatched. No field-pair matrix, node
correlation, quadrature, or spectral certificate is to be
computed here.

## Fixed input and prediction

Use beta \(11949/5000\), step \(h=31/50\), and integer
coordinate unit \(\delta=31/100\). For a raw triple
\((p,q,w)\), the actual fields are
\(b=\delta(p,0,0,0),\,d=\delta(q,w,0,0)\).
Use the integer Gram key
\[
 (m,n,t)=(\max(p^2,q^2+w^2),\min(p^2,q^2+w^2),pq).
\]
The actual Gram entries have the common scale
\(\delta^2=961/10000\).
The analytic screen labels are **max** for \(m\ge427\),
**both** for \(m<427,\ n\ge250\), and **directed** otherwise.
The analytic screen establishes the fixed true-node upper
target \(1231/2500\) by the paper theorem. The directed
label signifies a missing future certificate; it carries
no numerical value.

The primary rectangular list, cube criterion, tetrahedron
construction and integer bounding-box test are exactly
Sections 3–4 of the covering design. The predictions
are specified before executing the source:

| Quantity | Predicted count |
|---|---:|
| Raw folded rectangle | 1708 |
| Max-screen rectangle rows | 24 |
| Both-screen rectangle rows (after max) | 108 |
| Directed rectangle rows before symmetry | 1576 |
| Directed rectangle distinct Gram keys | 1551 |
| Degenerate directed rectangle keys | 110 |
| Candidate cubes | 734 |
| Candidate faces | 2515 |
| Candidate BCC tetrahedra | 10060 |
| Retained tetrahedra | 8266 |
| Retained raw oriented vertices | 1952 |
| Pruned distinct directed Gram keys | 1391 |
| Pruned distinct analytic Gram keys | 400 |
| Retained tetrahedra with all four vertices analytic | 167 |

The rectangular list is the sufficient simple upper
family independently of the optional pruned cover. The
pruned family may be used only after the independent
comparison of its entire geometry and directed/analytic
key inventory passes.

## Output schema

All CSVs have one header row, ASCII integer decimal
fields without padding or plus signs, and LF newlines.
No source output requires a floating-point field. Raw
triples refer to the \(\delta\)-integer oriented
coordinates; lookup by Gram key must not move the raw
tetrahedron vertices for barycentric calculations.

- **rect_raw.csv**: p,q,w,m,n,t,screen. All 1708 raw
  folded rectangle points with integer key and screen,
  rows sorted lexicographically on the first three
  integers.
- **raw_vertices.csv**: the same header and ordering,
  with the 1952 distinct raw oriented vertices of the
  pruned tetrahedral cover, including negative components
  where they occur.
- **rect_nodes.csv** and **pruned_nodes.csv**: m,n,t,p,q,w.
  Only directed keys, lexicographic order on the three
  Gram integers. One rational representative is selected
  per key from the rectangular directed points, preferring
  \(p^2\ge q^2+w^2\) if such a point exists and then
  choosing lexicographic order on \((p,q,w)\).
  Selection uses the entire rectangular list in both files
  to permit bytewise representative agreement on their
  intersection.
- **analytic_keys.csv**: m,n,t,screen. All distinct
  pruned analytic keys, with max screen taking precedence,
  sorted lexicographically by Gram key.
- **tetrahedra.csv**:
  p0,q0,w0,p1,q1,w1,p2,q2,w2,p3,q3,w3.
  Each row has four raw oriented vertices sorted
  lexicographically, and all rows are globally sorted
  lexicographically by those twelve integers.
- **summary.json**: schema YM-PAIR1g-cover-geometry-v1,
  rational step, coordinate scale, beta and true-node
  threshold encoded as numerator/denominator integer
  pairs, fixed geometry counts, source SHA-256, and
  row count and SHA-256 for each CSV. The independent
  source hash naturally differs and is not a comparison
  field.

All output paths are in a new output directory supplied
with --out-dir. The directory must not already exist.
The generator takes no other inputs. It fails closed on
a duplicate in the rectangle or candidate tetrahedra,
nonanalytic retained vertex outside the folded rectangle,
or any predicted count or output row count mismatch.

## Independent agreement and execution discipline

The independent author uses only the paper formulas,
count predictions and output schema. The primary
generator source is not shared with that author before
the independent source is frozen. The independent
reader must enumerate the full tetrahedra and node
keys, not merely reproduce the predicted counts.
Compare the six canonical CSV row sets and all summary
counts after the two output seals are present. The
criterion is exact equality of integer triples,
tetrahedron vertices, Gram keys, representatives,
screen labels and counts, with per-file bytewise
SHA-256 as a convenient stronger agreement check.
No tolerance or missing-row allowance.

After independent freeze and resource coordination,
run each geometry implementation once with a fresh
ym-mon sample and STATUS claim/release. One low-priority
CPU, 256 MiB virtual address cap and 60-second timeout
per run are sufficient registered bounds for this
small integer enumeration. Use external-drive storage
for receipts and output, with mount check before
creating the output directory. Preserve logs and any
partial outputs if a run fails. A disagreement or
partial output prevents using the pruned family.
No repair or repeat is automatic; any necessary
implementation correction is registered separately
before another execution.

No spectral node evaluations are authorized by this
registration. Directed spectral certificate source,
accuracy budget, prospective evaluation order and
independent numerical checks require a separate
registration. The paper's adaptive cube strategy is
prospective only and is not executed by this
fixed-geometry generator.
