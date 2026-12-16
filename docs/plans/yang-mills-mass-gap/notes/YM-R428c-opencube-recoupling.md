# YM-R428c L3c. Single-face characters at fixed electric connectors

## Result

On the words of [L2a](YM-R428c-opencube-wider.md)
through total label 28, two independent reductions
agree on all **188,865 squared transition amplitudes**
allowed by link fusion. They include 1,939 exact
zeros and 177,490 strictly between zero and one.
The largest character label is 14. There are 678
connector choices and 9,324 connector and face patterns.
The list is identical in all six cyclic charts.
Omitting the metric factor would change 21,151
fundamental checks. All tested reverse actions have
the correct signed metric adjunction.

[Registration](../ledger/evidence/YM-R428c/recoupling/design.md)
`f051198e`, first code `55fe99ec` and independent
code `9fdb07ed`. The signed recursion gives 67,276
negative entries in the chosen triangular half.
Only the squares have independent verification.
Subsequent absolute upper bounds need no sign choice.

## Tensor identity

Fix the four connectors r parallel to one axis.
All vertices are trivalent. A word has one normalized
intertwiner per vertex, with no multiplicity. With r
fixed the admissible near and far face labels are
independent. Multiplication by the near character
changes only near links. The [K5c1](YM-R428c-opencube-tensor.md)
formula uses just the two moving labels and connector
at each near corner. The metric ratio cancels the
far vertices and the connector dimensions. Thus the
normalized near matrix is independent of the far
state. The other face acts on the other tensor factor.
This is an identity before cutting the total degree.
That cut can correlate the two sets of labels.

For the fundamental trace action S here
take multiplication by the **ordinary character**
\(\chi_1\) in the rational coordinates, without
dividing the trace by two. The primary program uses
\(\chi_{s+1}=S\chi_s-\chi_{s-1}\) with initial
\(\chi_0=1\). Each link transition from x to w restricts
s to the intersection of their four tensor-product
ranges. Thus \(s\le14\) for the entries tested. The
recurrence first uses the rational coordinates and
then the target/source metric ratio for its square.
The term at step k can reach link label at most
\(7+k\). For the last relevant character m it must
also be at most \(7+m-k\) to contribute to an output
label by that step. The two-step subtraction does not
move a link and cannot violate this reach argument.
The intermediate link limit is at most 14. Scaling
each fundamental action by \(\operatorname{lcm}(1,\ldots,15)^4\)
makes it integral. The subtraction uses the square
of this scale. This retains every contribution to
the requested entries even if the intermediate
electric word leaves the degree-28 graph.

For the second calculation, use the local recoupling
coefficient. The usual spin-network plaquette reduction
is described by [Burgio et al., §4](https://arxiv.org/pdf/hep-lat/9906036#page=7).
At a moving edge i the normalized Peter–Weyl functions
contribute \(\sqrt{d_i/d_{i'}}\) on passing to the
output, where \(d_i=i+1\). The two Clebsch–Gordan maps
at a corner recouple the inserted s line with incident
i,j at fixed connector r. The absolute vertex coefficient
is \(\sqrt{d_{i'}d_{j'}}\) times the absolute
\(6j\) in the registration. This follows from the
unitary change of coupling order, pairing the two ends
of the character by the unnormalized identity. Each
moving link occurs at two corners. Squaring and multiplying
the edge and vertex factors leaves one \(d_i d_{i'}\)
per link. At s=0 the dimensions cancel exactly. The
ARM64 calculation uses the [Racah factorial sum](https://dlmf.nist.gov/34.4.E2)
with exact rational squares. Sol proposed the
factorization and gave the recoupling check. Kimi
K3.1 Pro via Pi independently implemented the Racah
evaluation.

For a direct norm check, freeze the other links and
translate or invert the moving link. These unitaries
preserve each spin subspace. The single-link block
from j to i of character multiplication, in normalized
matrix coordinates, is
\(\sqrt{d_j/d_i}\,\Phi\) with
\(\Phi(X)=U^*(X\otimes I)U\), where
\(U:V_i\to V_j\otimes V_s\) is the Clebsch–Gordan
isometry. By the projection inequality
\(\Phi(X)^*\Phi(X)\le\Phi(X^*X)\).
Schur's lemma and the trace give
\(\operatorname{Tr}_{V_s} UU^*=(d_i/d_j)I_j\).
Consequently this scaled block contracts the
Hilbert–Schmidt norm. Integrating over the frozen
links and restricting to the physical space proves
the unit bound on each entry. On the full
single-link block a character input attains it
in an allowed channel.

## Replay

Use the two L2a raw files and the absolute
`ledger/evidence/YM-R428c/recoupling` directory for SRC.
Use one registered CPU on the desktop and one on the
ARM64 Mac. Bring back the second output for comparison.
All claims ended.

```sh
python3 -I -B "$SRC/characters.py" "$RAW/desktop.bin" >squares.txt 2>characters.log
python3 -I -B "$SRC/sixj.py" "$RAW/mac.bin" >other.txt
cmp squares.txt other.txt
sha256sum -c "$SRC/results.sha256"
```
