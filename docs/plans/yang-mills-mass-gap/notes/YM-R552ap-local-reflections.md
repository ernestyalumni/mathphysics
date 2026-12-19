# YM-R552ap. Finite local normalization by partial reflections

## Result

R552ao can use only a fixed finite list of local products for
normalization on each fixed layout. Their number and physical
diameters are independent of the cutoff, opening and large period.
The price is a small loss in the replacement exponent that can
be made arbitrarily small before taking any limits. This keeps
both directions of the returned sign criterion and the squared
error threshold. The list can be very large.

## Labels

**Conjectured** for this paper reduction conditional on R552aj–am
and R552ao. **Source-claims** for fine Wilson reflection positivity,
the issued estimates and native reconstruction. No estimate of
the physical signs.

## Evidence

### 1. Fine reflection rule

Use the notation and assumptions of R552ao at `ce3f0918f`.
Fix a layout, common cell level \(m\), stop \(l\) and
\(0<\sigma<1/8\). We change only its admissibility condition
(2) and the error budget (5). Work with a single future word
\(w\) of \(s>0\) sites and the reflected word. All \(2s\)
occupied cells are distinct. Use integer lifts on the \(m\)-grid
about zero. For each axis \(i\) list the distinct occupied
coordinates in increasing order, of length \(n_i\le 2s\).
Label them by their original coordinates. A tuple of labels
specifies an original occurrence, including its side of the
reflection, or a hole of value one. All other cells also have
value one.

Regard every occurrence as the canonical oriented copy of a
zero-cell template. For a reflected occurrence use its own
template with the time flip and conjugation as in R552ak
Section 7. Reflection through zero preserves index parity.
Consequently the reflected error has the same full root as the
original. We will also use different templates in different
cells, always with the prescribed orientations.

Split one axis between consecutive listed slices, at a cell
seam immediately after the left slice. In integer coordinates
reflection at the seam preceding \(u\) sends \(j\) to
\(2u-1-j\). It flips just that parity. Let \(Z\) be the
normalized fine expectation of the entire product. The two
children keep respectively the left or right part and fill
the other half by its reflected copy. Then
\[
                |Z| \le |Z_{\rm L}Z_{\rm R}|^{1/2}.               \tag{1}
\]
Indeed `Tiling.assign` and `reflect_equation` copy labels with
the required complex conjugations in the functions. This is
`fold_both` with the right half first expressed in the left
frame. The fine normalizing partition function cancels. All
templates have the interior property used in R552ak. The
odd cell side gives the link cut. The period is taken large
enough that the opposite seam sees no listed slices and the
two sides fit in the chosen halves. This can be imposed at
once for a fixed finite tree. No reflection inequality on a
coarse effective density is used.

Thus the new list for a retained prefix is the prefix followed
by its reverse. For a suffix it is the reverse followed by the
suffix. Keep actual distances in the reflected positions,
including any gaps. All other axis lists are unchanged. The
Cartesian label rule still applies. Give each child half the
parent weight. The weighted number of copies of **every**
original occurrence is conserved, since its multiplicity in
the two children sums to twice its parent multiplicity.

### 2. How much unresolved volume remains?

Use this algorithm separately on each axis. Stop if all symbols
are equal or if \(h\) splits have occurred on this path. For a
list with \(T>0\) neighboring changes of symbol, split at
change \(j=\lceil T/2\rceil\), counting from one. The children
have respectively \(2(j-1)\) and \(2(T-j)\) changes, since
a glued run has equal adjacent symbols. Both counts decrease
when \(T\) is odd. When \(T\) is even one drops by two and
the other stays fixed.

Write \(u(n,h)\) for the sum of leaf weight times list length
over leaves still having changes, starting with \(n\) distinct
symbols. This is an exactly specified dyadic number. For
\(T_0=n-1\) one upper bound is
\[
 u(n,h)\le n\,2^{-h/2+2T_0+2}
                 \sum_{j=0}^{T_0}2^j {h\choose j}.                \tag{2}
\]
Indeed an unresolved path has length \(h\), with at most
\(T_0\) drops and at most one choice at a nondrop. This gives
the sum in (2) as a path count bound. After the first split
the list is palindromic. In such a list of length \(r\) with
even \(T\ge2\), central run length \(b\) and final run length
\(a\), the nondrop child keeps the central run and the right
half beyond it. Its length is \(r+b\), its central run has
length \(2a\), and \(2a\le r-b\). Hence two successive nondrops
give length at most \(2r\). Charge the first split, every drop
and at most one unpaired step per remaining nondrop stretch
a factor two each. There are at most \(2T_0+2\) such exceptional
steps. Pair the others. Multiplying by \(2^{-h}\) gives (2)
with room. For example \(abc\) gives \(aa,cbbc\), so
\(u(3,1)=2\). Merely counting paths without controlling length
would miss the amplification of the retained half.

Run the four axis trees in succession. Their choices and weights
factor since the other lists are unchanged. A fully resolved
leaf repeats a single original occurrence or only holes. By
conservation of total weighted length on each axis, the sum of
weight times Cartesian size over all remaining leaves is at most
\[
           U_w(h)=\sum_i u(n_i,h)\prod_{j\ne i} n_j
                   \longrightarrow 0.                            \tag{3}
\]
This counts even the holes. A constant list stops immediately.
For the empty word take \(U_w=0\) and zero error. In each axis
one split at most doubles the bounding interval length measured
in cells. Thus for fixed \(h\) every array fits in a bounded
physical box, possibly much larger than the word.

### 3. Use local output products

For each future occurrence and its reflected partner take the
fully resolved leaves repeating either one. Evaluate each leaf
using the actual output \(Y_k\) and the oriented copies of
\(H_z\) or its reflected template. For a leaf with \(r\)
copies use the absolute expectation of their product to the
power \(1/r\). Write \(r_{\rm loc}(z)\) for the maximum of
these numbers, zero if the list is empty. Require
\[
              r_{\rm loc}(z)+a_k^\sigma\|z\|_1\le1.              \tag{4}
\]
The list depends on the occurrence and word. It uses all
original positions in the layout to form the trees even when
the coefficients happen to vanish. The condition is positively
homogeneous in the sense that its left side scales linearly
under positive real scaling. No triangle inequality for it
is needed.

At distinct cell centers the history seed cones are disjoint
given the fine field. By R552aj Section 3 and the aligned kernel
symmetries each such product expectation is the fine expectation
of the corresponding copies of \(b_z\) or its reflection.
Applying the full fine chessboard inequality with holes gives
\(r_{\rm loc}(z)\le R(z)\) of R552ao (2). In particular all
matched native approximants after the fixed scaling in R552ao
Section 4 remain admissible. We need a converse **error bound**
for the larger class.

Use \(R_d^*,\rho_d\) from R552ao (5) and put
\[
 M_k=\max\left(1,\max_d\frac{2a_k^{-d-\sigma}}{\zeta_{d,k}}\right),
 \qquad
 \Delta_{\rm loc}(k)=\max_w M_k^{U_w(h)/2}
            \left[\prod_{x\in w}(1+\rho_{d_x}(k))-1\right].       \tag{5}
\]
The maximum in \(M_k\) uses the finite degree list, with
\(M_k=1\) for an empty list. By the penalty alone,
the error \(E_z=b_z-O(\sum_jz_jv_j)\) has full fine root
at most \(\rho_d\) as in R552ao. The full root of \(b_z\)
is at most its supremum, at most \(M_k\) by R552ak (3).

Expand the difference of the product of \(b_z\)'s and the
product of \(b_z-E_z\)'s. For each nonempty subset \(S\)
of future occurrences take the term with errors on \(S\) and
pullbacks elsewhere. Apply (1) recursively to its reflected
norm **squared**. On fully resolved leaves of pullbacks, (4)
gives a bound one. On fully resolved error leaves the full
fine chessboard inequality gives a factor \(\rho_d\) per copy.
On all other leaves use that same inequality with \(\rho_d\)
per error and \(M_k\) per pullback. Multiply with the leaf
weights as exponents. Each original error and its reflected
partner together have weighted multiplicity two. By (3) the
weighted count of unresolved pullbacks is at most \(U_w(h)\).
After the square root the term costs at most
\[
                 M_k^{U_w(h)/2}\prod_{x\in S}\rho_{d_x}(k).
\]
No division by a product expectation occurs. Summing and using
the outer coefficient budget gives R552ao (6) with (5) here.
Centering is still an orthogonal projection in the reflection
seminorm.

### 4. Order and certification

With \(s_k=\log(1/a_k)\), the formulas for `fly`, `fog` and
`hatBeta` give \(\log(1/\zeta_{d,k})=o(s_k)\) for each fixed
degree, since the exponent is fixed and the base affine in
\(s_k\). Thus \(\log M_k\le(d_{\max}+\sigma+o(1))s_k\).
For a nontrivial list choose **fixed** \(h\) so that
\[
          \gamma=1/8-\sigma-
             (d_{\max}+\sigma)\max_w U_w(h)/2>0 .
\]
This is possible by (2)–(3). Then
\(\Delta_{\rm loc}(k)=O(\exp[-(\gamma-o(1))s_k])\).
No growth of the tested physical boxes with \(k\) is required.

In R552ao take the supremum using (4) at each regulator. For
fixed \(k\), bounded coefficients and bounded pullbacks for the
joint Gram construction there follow from the penalty alone.
Take the inner cutoff upper limit at fixed sufficiently large
issued period, then the same outer upper limit, then the lower
limit as \(k\) increases. The proof of R552ao (7)–(9) now uses
\(\Delta_{\rm loc}\) instead of \(\Delta\). In particular the
three-delay threshold is \((1-q)^2\Delta_{\rm loc}^2/4\)
and the centered two-reading threshold is
\((1-q)\Delta_{\rm loc}^2\). Conversely the matched tests
already fit (4), so vanishing lower limits on **all** finite
lists still imply the respective native targets with common
\(q\). No claim for a single word follows in the reverse
direction.

For a proposed witness one can enforce (4) by certifying
\(a_k^\sigma\|z\|_1\le1\) and, for each resolved product with
enclosure center \(c\) and radius \(e\), checking
\[
                |c|+e\le(1-a_k^\sigma\|z\|_1)^r .
\]
These inequalities must hold along the return used for the
witness. The signed readings still require the separate
finite and return charges of R552ao Section 5. Locality does
not imply manageable absolute accuracy for large \(r\).

### 5. Source checks

Here `FAO` and `FAK` are the corresponding repository-relative
note paths. `so` displays numbered Lean lines of the pinned
November source at `c1bb5a5566b2bad9d593980d470439f815895317`.

```sh
git show ce3f0918f:$FAO |sed -n '1,146p;191,222p'
git show ce3f0918f:$FAO |sed -n '147,190p'
git show ce3f0918f:$FAK |sed -n '92,102p'
git show ce3f0918f:$FAK |sed -n '63,94p;360,378p'
so() { git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
so YM/Cells/Tiling '80,96p;156,160p;220,226p'
so YM/Cells/Copies '120,136p'
so YM/Cells/Polar '67,78p;88,104p'
so YM/MergeProof/Stove '34,39p'
so YM/MergeProof/Tender '10,15p'
so YM/RG/History '70,72p'
```

## Not done / not checked

**GAP:** Neither the returned sign nor a physical mixing estimate
is derived. The full fine roots remain in the theoretical input
for the source errors. The output tests no longer require their
extensive products. No measurements or independent review here.

## Resume here

Audit the palindromic nondrop estimate, the handling of the
reflected template and the weighted multiplicity in (5).
Check direct influence bounds for separated marked output cells.
