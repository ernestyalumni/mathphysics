# YM-R552cc. Author corrections and a limiting-duration control

## Result

This implements the BM, BW and BX precision requests of
the independent Opus reviews. At the four-step bridge the
fair-bit control satisfies the likelihood test with trace
duration exactly four strides. Merely approaching four
strides from above can instead make that test fail, even
with a bounded trace and a vanishing short-angle defect.
The endpoint persistence implication remains open.

## Labels

**Conjectured** for the endpoint argument pending review.
**Source-claims** for the November contracts checked
below. Read with the updated R552bm, R552bw and R552bx
in this submission. The exercise concerns a sufficient
comparison between probability laws, with no Wilson
counterexample or gap claim.

## Evidence

### 1. What changed

* R552bm Sections 1–2 now cite `side_four` and verify
  the nonnegative fine coupling in `Cells.laws`. They
  quantify \(4hL>10q\) and specify \(q_R\) and the
  filling smallness test at the raised repair threshold.
  The full posterior chart remains a separate premise.
* R552bw Section 4 gives the fixed-regulator scope of
  the positive Taylor dictionary, including the linear
  degree requirement in \(2\beta M_s\) for that tail
  budget. The trial current identities are unaffected.
* R552bx now separates the short trace on the same
  spatial section and coupling from scalar information
  at the full issued period. It labels the equality
  question separately from its Hilbert–Schmidt argument.

These address R552bm-opus-review items 1–3 and
R552bx-opus-review W1 and X1–X2. The limiting-duration
example below supplements the review's exact-duration
comparison.

### 2. Same limiting duration, different likelihood behavior

Fix an even number \(m\ge8\) of sample strides \(h>0\)
on a ring of period \(P=mh\). The tree in R552bx
Section 2 with \(k=2\) visits a four-step node. There
the successive pieces have lengths \(h,2h,h\).
Use \(n\) independent fair signs on each slice and
the tensor product of the positive one-coordinate
transition densities
\[
                K_t(u,v)=1+e^{-tE_n}uv
\]
against the uniform law on signs. Take the underlying
mesh \(h/n\). For aligned trace duration \(\tau_n\)
set \(E_n=\log(n)/\tau_n\), \(z=e^{-h E_n}\).
Then \(S_n(\tau_n)=(1+1/n)^n\le e\).
These are genuine semigroup powers. Write \(x,y\)
for the two node pins and \(u,v\) for its inner
readings at offsets one and three.

As in R552bu, \(J\) uses the actual joint bridge while
\(R\) reads \(u,v\) independently given the same
exterior. Both laws keep the actual distribution of
the exterior. In either case different sign coordinates
are independent including their exteriors. For one
coordinate the likelihood \(dJ/dR\) is
\[
         r_i=\frac{(1+z^2uv)(1+z^4xy)}
                        {(1+z^3uy)(1+z^3xv)} .                 \tag{1}
\]
The full likelihood is \(r=\prod_i r_i\).

**Exactly four strides.** At \(\tau_n=4h\), \(nz^4=1\).
We have \(|r_i-1|\le C z^2\) uniformly for all large
\(n\) and \(\mathbb E_R r_i=1\). Thus
\[
 \mathbb E_R(1/r_i)=1+\mathbb E_R[(r_i-1)^2/r_i]
                               \le 1+C' z^4 .
\]
The product gives \(\sup_n\mathbb E_R(1/r)<\infty\)
over all sufficiently late indices, proving the lower
tail condition R552bx (2) by Markov. This particular
family gives no failure at exact equality.

**Approach from above.** Instead put
\[
       \tau_n=4h+(h/n)\lceil n/\sqrt{\log n}\rceil
                  \quad(n\ge2).
\]
Still \(\tau_n\to4h\), yet
\(\log(n z^4)=(1-4h/\tau_n)\log n\to+\infty\).
Under \(J\) integrate both arcs to see
\[
 \mathbb E_J[uv]=\frac{z^2+z^{m-2}}{1+z^m}\sim z^2 .
\]
Under \(R\) the two conditional means are
\((zx+z^3 y)/(1+z^4xy)\) and
\((z^3 x+zy)/(1+z^4xy)\).
Their product is \(z^2xy+O(z^4)\) uniformly.
The actual pin mean is
\(\mathbb E[xy]=(z^4+z^{m-4})/(1+z^m)=O(z^4)\).
Consequently \(\mathbb E_R[uv]=O(z^4)\).
The empirical mean of the \(n\) products has variance
at most \(1/n\) under either law. For the event \(A_n\)
that it is below \(z^2/2\), Chebyshev gives
\(R(A_n)\to1\) and \(J(A_n)\to0\). For each fixed
\(\epsilon>0\),
\[
     R\{r\ge\epsilon\}\le R(A_n^c)+J(A_n)/\epsilon\to0 .
\]
Hence the lower-tail test fails. The shift of the trace
time is essential to this example. It does not meet
the strict limiting inequality of R552bx.

### 3. Why this leaves persistence open

At any fixed sign pins the one-coordinate maximal
centered correlation for a four-step node is
\(z^2(1-z^2)/(1-z^6)\). Indeed the middle transition
has determinant \(z^2\) in probability coordinates,
and the products of the two entries of an outer
row and of a three-step row are \((1-z^2)/4\)
and \((1-z^6)/4\). Apply the determinant calculation
of R552bz Section 3. For the shortest three-step
node the corresponding value is \(z/(1+z^2)\).
Both go to zero. Products of centered bit bases
diagonalize the conditional predictions, so these
remain the maximal correlations on the vector
slices for any given vector pins. Thus the short
angle holds eventually for any fixed positive
coefficient. The four-step binary test also holds
by R552bu Section 1 even as the likelihood degenerates.
This distinguishes failure of a proof input from
failure of the claimed physical implication.

### Source checks

The local paper session read the cited source projections
and comparison notes in the terminal. With `S` the pinned
November checkout and `N` the program notes directory,
the source and note checks included

```sh
git -C "$S" rev-parse HEAD
cd "$S/lean/YM"
nl -ba Lattice/Scale.lean | sed -n '62,74p'
nl -ba Cells/Certificate.lean | sed -n '17,27p'
nl -ba RG/History.lean | sed -n '89,103p;200,231p'
```

The source pin was `c1bb5a5566b2bad9d593980d470439f815895317`.
From the isolated worktree the checks included

```sh
cd "$N"
sed -n '88,116p' YM-R552ay-gas-repair.md
sed -n '36,48p' YM-R552aw-curvature-tails.md
sed -n '51,94p' YM-R552btr-thermal-angle-review.md
sed -n '40,75p;127,150p' YM-R552bu-bridge-overlap.md
sed -n '190,220p' YM-R552bz-mixed-tail.md
```

## Not done / not checked

**GAP:** the four-stride endpoint for persistence is open.
No Wilson trace bound, signed inequality, posterior
comparison, Lean build or numerical measurement here.

## Resume here

Check the actual pin mean and the difference between the
two trace sequences. A proof at limiting equality has to
allow a vanishing likelihood on typical independent reads
or strengthen the time-alignment or uniformity assumptions.
