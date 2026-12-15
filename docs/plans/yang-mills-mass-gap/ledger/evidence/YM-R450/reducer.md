# Exact reduction for the R450 fixture

Run the reducer with Python 3.10 or later. Supply two or three normal
row files in the registered order and the registered pilot file from the
CUDA column-swap mutant. Keep timings and other diagnostics on stderr
when generating the readers' row files.

```sh
python3 -I -B reduce.py --pilot --mutant bad-pilot.txt \
    desktop-pilot.txt independent-pilot.txt laptop-pilot.txt

python3 -I -B reduce.py --mutant bad-pilot.txt \
    desktop-full.txt independent-full.txt laptop-full.txt
```

The third normal file is optional. The mutant file is required for both
commands and always has the pilot layout. The reducer checks its exact
01/23 column relabeling throughout the pilot and requires a changed
allowed mask for the identity field with its first face active. The
normal input files must match record by record and contain exactly
12,480 or 798,912 records as selected. The verification streams one row
per file at a time.

## Independent checks at one long axis

On the specified \((1,1,1,L)\) geometry the center incidence of each
face in plane 01, 02, or 12 is zero. Its two links each occur twice.
Any selected faces of that plane constrain the plane's twist to
their common sign, and conflicting signs give an empty allowed set.
In plane \(i3\) the two axis-3 link occurrences cancel. The remaining
center incidence is the difference of the axis-i links at neighboring
sites on the length-L cycle. The selected rows are independent unless
all L are selected. A complete cycle loses one rank and constrains
the seam bit to the parity of the selected signs. This also treats
the length-one cycle as one zero row and the length-two cycle as two
copies of the same binary row.

The three cycle families act on disjoint link variables. This gives
the exact rank and the fixed twist bits independently of either
reader. The reducer uses the specified signed unit quaternions with
common integer denominator two to form the actual plaquette traces.
It compares the structural rank and allowed set with every row,
including empty sets and masks of zero activity weight. Every nonempty
allowed set must be a coset with size \(2^{6-d}\) when d twist bits
are fixed. Its Walsh transform is checked against the fixed-bit
annihilator, Fourier inversion and Parseval.

For a separate partition sum the reducer enumerates all \(2^{4L}\)
indexed link-center words from the four oriented plaquette link
occurrences, including repeats. It groups those words only when they
have identical full curvature. For each twist it sums the exact direct
plaquette weights over that histogram. This sum uses no active masks.

## Integer moment conventions

For each q and field, accumulate
\(V_P=W_P2^{4L-r_P}\) by allowed set S. Every raw partition must match
the separate link-center sum. Let \(F_S(h)\) be the Walsh transform
of the indicator of S, and let \(D=\sum_S V_S|S|\) denote the total
mass, where \(V_S\) now includes every active mask in the coset group.
Here all first- and second-moment numerators use denominator D.

- For a sign h the signed first numerator is
  \(\sum_S V_S F_S(h)\), which must match the signed sum of the direct
  partitions. The raw second numerator is D. The conditional second
  numerator is \(\sum_S V_S F_S(h)^2/|S|\).
- For the ordinary observable \(64\mathbf 1_{\{z=0\}}\), the first
  numerator is \(64Z[0]\). The raw second numerator is \(64^2Z[0]\).
  The conditional second numerator is
  \(\sum_{S\ni0}64^2V_S/|S|\).

These are integers because the nonempty sizes divide 64 and the
nonzero Walsh coefficients have absolute value \(|S|\). The
conditional second moments are also computed from the independently
fixed twist bits. The raw and conditional means agree, so their
variance difference is exactly the difference of the two second
moments. Output reports the minimum and maximum over nontrivial signs
and the ordinary drop, using exact rational numbers. Empty affine sets
contribute zero even when the mask's activity factor is positive.
A zero activity factor likewise contributes zero. The empty active
mask has weight one and its allowed set contains all 64 twists.

Use `--details` to print every partition and moment numerator with
its denominator. A `moment` record has q, L, field, h, denominator,
signed first numerator, raw second numerator and conditional second
numerator. An `ordinary` record omits h. Use `--timings` to see
elapsed reduction times on stderr.

This registered geometry exercises period-one incidences but has only
one long axis. Before relying on arbitrary 4D geometries, register a
new mixed two-long-axis sparse active-mask control. The exact finite
variance comparison gives no physical mixing estimate.
