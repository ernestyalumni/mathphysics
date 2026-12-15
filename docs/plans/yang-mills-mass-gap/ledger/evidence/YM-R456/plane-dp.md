# R456 exact planar coefficient replay

Use Python 3.10 or later. The full command prints the twelve registered
`CASE L NUM DEN` rows in ascending L, with case order
`rotor r18 r12 r34`. The pilot prints only the four L=2 rows.

```sh
python3 -I -B plane_dp.py
python3 -I -B plane_dp.py --pilot
```

Both commands use the coefficient formula in the R456 note. The program
constructs all indexed positive bonds, including both parallel bonds
at L=2. For every subset it compares the full boundary obtained by
XOR of indexed faces with the one obtained by testing the two face
starts adjoining each positive bond. It checks closed and even-boundary
cases, complements, the perimeter bound, and a quarter-turn of the
face labels.

## Rank-scaled integer recurrences

Within a calculation let \(B\) be the least common multiple of the
reduced denominators of the proper-subset inverse weights. Let
\(a_S=B w(S)\), where \(w(S)=2/(3b(S))\) for the rotor and
\(w(S)=p^{b(S)}/(q^{b(S)}-p^{b(S)})\) for the Wilson input \(r=p/q\).
At rank \(k\), represent \(f(S)\) by \(F(S)=B^k f(S)\).

- The rotor sums only the immediately preceding subsets and multiplies
  by \(a_S\). It starts with \(F(\varnothing)=1\), and the full-plane
  sum has no final inverse.
- The Wilson calculation maintains
  \(R_k(S)=B^{k-1}\sum_{T\subseteq S,\ |T|<k}f(T)\) for unprocessed
  subsets at rank \(k\). At that rank \(F(S)=a_S R_k(S)\).
  The in-place subset zeta transform of the rank-\(k\) numerators
  gives \(Z_k(S)=\sum_{T\subseteq S,\ |T|=k}F(T)\).
  Update future-rank accumulators by \(R_{k+1}(S)=B R_k(S)+Z_k(S)\).
  Before rank one the accumulator is one from the empty subset. At
  full rank the accumulator is the strict-subset sum numerator, and
  it receives no final inverse.

Both final numerators have proper-subset denominator \(B^{L^2-1}\).
The additional Haar factor is \(4^{-L^2}\). The Wilson implementation
has two live integer arrays of size \(2^{L^2}\) and uses one ranked
subset transform per proper nonempty rank. It does not construct the
full family of ordered partitions at L=3 or L=4.

The separate L=2 control enumerates the 24 rotor orders and 75 ordered
Wilson partitions using the explicit adjacent and diagonal pair
perimeters. It verifies the rotor value \(5/13824\) and compares the
Wilson sum to the polynomial in the two perimeter weights. The
implementation also checks the factorial rotor lower bound at even
area and strict Wilson monotonicity in r on every requested shape.
These checks validate the finite coefficient formula and do not
supply a uniform remainder or a continuum gap.

The independent Kimi K3.1 reader was given the formulas, geometry, and
decision rule. It uses separate indexed bond adjacency and rank-common
denominators. Keep its raw `CYL CASE L NUM DEN` records, and remove only the
leading `CYL ` in the comparison. A missing prefix, nonzero exit, missing
record, or byte mismatch after normalization fails the agreement gate.
