# YM-R552ap. Withdrawal of the proposed finite local normalization

## Result

**Withdrawn by R552apr.** The unresolved volume bound (2)
at `2f297663d` is false. Interior symbols retain all their
weighted mass on unresolved leaves under the proposed linear
folds. Use R552ao with the full copied root. No local replacement
for arbitrary layouts follows from the withdrawn argument.

## Labels

**Reproduced** for the PI counterexample at the first two
splits in Section 2. **Conjectured** for the general obstruction. **Conjectured** for the earlier
R552ao criterion with its original conditions. **Source-claims**
for fine reflection positivity and the schedule formulas.

## Evidence

### 1. Fine reflection rule

Use the notation and assumptions of R552ao at `ce3f0918f`.
Fix a layout, common cell level \(m\), stop \(l\) and
\(0<\sigma<1/8\). Keep its original condition (2)
and budget (5). Work with a single future word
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

### 2. Counterexample from the PI review

Starting with \(abc\), split \(a\mid bc\). The two lists are
\(aa\) and \(cbbc\). Under the median-change rule the second
list splits at \(c\mid bbc\), so its unresolved child is
\(cbbbbc\). The central run doubles because it is the **first**
run of the retained suffix. It is not the final run. Inductively
the unresolved list at depth \(h\ge1\) is \(c b^{2^h} c\),
with weight \(2^{-h}\). Thus \(u(3,h)=1+2^{1-h}\).
The earlier right side of (2) tends to zero. The error is in
the length bound, even though the path count is small.

The PI also observed a choice-independent obstruction. Every
nonempty prefix of a list beginning and ending in \(c\) starts
in \(c\). Every nonempty suffix ends in \(c\). Each reflected
child therefore begins and ends in \(c\). Inductively every
resolved nonempty descendant of \(cbbc\) consists only of
\(c\)'s. The weighted multiplicity of \(b\) below that node
is conserved at one in the original tree, all unresolved.
Splitting \(ab\mid c\) first gives the symmetric obstruction
with endpoint \(a\). More generally, after the first split
each nonempty child has both endpoints equal to an endpoint
of the original list. No strictly interior distinct symbol
can ever be isolated by these operations. Extra folds on
other Cartesian axes preserve its total weighted multiplicity.

### 3. Consequence

The asserted vanishing in old (3) and the subsequent choice
of depth in old Section 4 are unsupported. The unresolved
factor can consume the entire exponent. The local normalization,
its claimed two-way test and the associated squared thresholds
are withdrawn for general layouts. A list with at most two
positions in each axis is resolved in one split per nonconstant
axis, but that restriction gives no determining family here.
The obstruction concerns one-seam linear lists whose opposite
seam stays outside the occupied interval. It does not apply
to the full periodic chessboard inequality in R552ao.

### 4. Independent schedule fact used by R552aq

With \(s_k=\log(1/a_k)\), `fly` is `fog` evaluated at
\(\widehat\beta_k={\rm bar}+{\rm slopeConstant}\,s_k\).
For fixed degree the inverse of `fog` is a fixed power of
that argument. Hence \(\log(1/\zeta_{d,k})=o(s_k)\).
This is the only R552ap input in R552aq Section 4. Its
matched word bound uses R552am (3) and R552ak Section 6
with this elementary estimate. R552ar uses R552aq and has
no direct partial reflection input.

### 5. Source checks

In addition to the prior inputs below the following commands
checked the failed step and its downstream uses at `2a5cb228d`.

```sh
git show 2a5cb228d:$FAP |sed -n '1,21p;82,119p;187,197p;247,265p'
git show 2a5cb228d:$FAQ |sed -n '234,243p'
git show 2a5cb228d:$FAR |grep -in "552ap"
git show 2a5cb228d:$FAQ |grep -in "552ap"
```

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

**GAP:** No proof of a purely local normalization for general
layouts. The original full product can have a prohibitive
certification cost. This correction supplies no physical sign.

## Resume here

Keep R552ao unchanged. A future local approach must overcome
the interior-symbol obstruction, for instance by a different
inequality controlling a long repeated interior block.
