# YM-R428c L4e. Splitting return paths by the SU(2) center sign

## Result on one spatial cube

At the **same** cuts and trial directions as
[L4d](YM-R428c-opencube-cover.md), keep the grading
of the full middle operator. The resulting all-spin
enclosures on the open spatial cube imply
\[
 0<\beta\le4 \quad\Longrightarrow\quad
 \lambda_1/\lambda_0\le0.574011899293,\qquad
 -\log(\lambda_1/\lambda_0)>0.5412.
\]
The second inequality uses \(2(1-x)/(1+x)\).
This time step, normalization and geometry are the
ones in L4d. The estimate is conditional on the
cited earlier proofs and pending independent source
review. It gives no volume or continuum lower bound.

| Equal beta or interval | Ratio lower | Ratio upper |
|---|---:|---:|
|0.5|0.000227389042|0.000229184047|
|2.3898|0.029982833530|0.085328489058|
|3|0.030899495935|0.131697233759|
|[3.975,4]|0.018122139294|0.574011899293|
|4|0.019370580149|0.539061645577|

Lower endpoints are rounded down and uppers up.
The final interval gives the worst upper. The
registered common 0.75 and point 0.70 targets
both pass. Only [3.975,4] misses the 0.55 test.
All 404 return costs improve. At beta 4 the
old cost was above \(2.6911482\cdot10^{-6}\) and
the new cost is below \(1.3435038\cdot10^{-6}\).
This exceeds the targeted factor 1.5. In these
repeated data an earlier spatial comparison point
no longer improves the upper on any interval.
Removing the direct L4c lower estimate now leaves
a worst upper of 0.575794. Thus the relative
benefit of improving the vacuum and improving
the return control depends on the other errors.

## Exact sign selection

On a link of direction i with base x multiply
the link by the center sign
\((-1)^{\sum_{j<i}x_j}\). The product around
every face is −1. The induced involution J on
physical states commutes with total degree
projections and with the electric multipliers.
A spin word of twice-spin labels n has parity
equal to the mod-two pairing of n with the
exponent cochain. In particular
\(JAJ=-A\) for A the sum of the six fundamental
face traces divided by twelve. The grading applies
to **powers** of A. In general the two signs are
mixed by the spatial exponential.

Every cubic symmetry changes this cochain by
a closed cochain, which is a vertex coboundary
on the simply connected cube. Its action is
trivial on the physical space. This also proves
that summing coordinates above i instead of
below i gives the same parity. Let \(P_r\)
project to sign \((-1)^r\), r=0,1. Cutting the
input to one of these subspaces therefore preserves
complete cubic orbits.

Write B for the external cutoff times \(\sqrt D\),
P for the internal degree projection and
\(X_k=(1-P)AP(PAP)^kB\).
The grouped proof in [L1a](YM-R428c-opencube-isostep.md)
uses entrywise absolute values on the individual
columns **before** taking orbit sums. It applies
to each \(X_k P_r\) with its own initial orbits.
A signed sum of columns restricted to just invariant
vectors would be insufficient. Using the error
allowance in [L2c](YM-R428c-opencube-hopgap.md)
on that subset gives exactly the bounds
\(\|X_k P_r\|\le m_{kr}/H\) in the
[registration](../ledger/evidence/YM-R428c/parity/design.md).
From starting degree at most 16, four steps
can reach degree 32 but cannot leave. Thus
\(X_0,\dots,X_3=0\).

For a unit vector v put \(u_r=\|P_r v\|\).
In the full first-exit and last-return identity
of [L1b](YM-R428c-opencube-isogap.md), the term
\(\langle X_kP_r v,A^j X_lP_q v\rangle\)
vanishes unless
\[
  k+l+j+2\equiv r+q\pmod 2.
\]
Its absolute value is at most
\(u_r u_q m_{kr} m_{lq}/H^2\). The power j
is unrestricted and can include any number of
further excursions. Sum over j with the Poisson
weights of the full step. The survival function
now includes only orders of the prescribed parity.
In the integer upper \(T_{mp}\) the same tail
above order 200 is charged to both signs. The
normalizer is rounded down. Thus the cost from
\(k,l\le80\) is bounded by \(u^TFu/H^3\) with
the symmetric two-by-two F of the registration.
Maximizing over the single unit vector of norms
u gives the larger eigenvalue of F as an upper.
The remaining higher k,l terms use the original
L2c end allowance. This proves the new operator
error since the entire difference is self-adjoint.
Sol suggested retaining both parities in one small
matrix. All other estimates and the coverage proof
of L4d are unchanged.

## Evidence and independence

Design 3414cf9b, implementations 3e1ad00e. The
desktop summed by total order after first convolving
the two sign sequences. The ARM64 calculation used
the earlier independent Kimi K3.1 Pro label and
interval routines and direct double sums supplied
by a local Qwen-family model (Qwythos 9B Q5_K_M).
Both sides used the separate L4a files. All 54
split rows, 404 cost rows, 404 reconstructions
of the original mass and absolute orbit totals,
and all 53 final decisions agree. The old and new
intervals are nested. The cost checker also tests
the exact quadratic inequalities defining the
smallest upward-rounded final eigenvalue cost.

The first local model draft confused bit and field
widths and was rejected without running. A separate
local Mac inference did not return code within its
limit. The narrower Qwen calculation on the desktop
gave the sign and the four matrix entries. Before
freezing and running it, Codex corrected the ceiling
arithmetic for the input bounds, the parity-tail
indices and normalizers, and the scaling of the last
eigenvalue ceiling. Codex also provided the input
adapter. These are two arithmetic routes with shared
editorial intervention. Keep a fresh cross-family
review open before program reliance.

## Reproduction

Use absolute SRC for `ledger/evidence/YM-R428c/parity`
and COV for the L4d scratch. GRAPH, ORIG and NEW
as in L4d. Stage the second program and `core.py`
alongside `other.py` and `other_bounds.py` from L4d
on ARM64 and return the two text files. Claim each
host first. The two intermediate `bounds.txt` files
reuse L4d layout and zero the four unused ratio
fields. Use `cover.txt` for the final decisions.

```sh
python3 -I -B "$SRC/split.py" "$GRAPH" "$ORIG" "$NEW/desktop.bin" >cost.txt
python3 -I -B independent.py "$GRAPH" "$ORIG/orbits.txt" "$NEW/mac.bin" >other-cost.txt
python3 -I -B "$SRC/compare.py" "$COV/statistics.txt" >verification.txt
python3 -I -B "$SRC/../cover/decide.py" decide >cover.txt
python3 -I -B "$SRC/../cover/check.py" other-bounds.txt "$SRC/../twotrial/summary.txt" "$SRC/../rectangles/cost.txt" >other-cover.txt
python3 -I -B "$SRC/../cover/decide.py" report >report.txt
python3 -I -B "$SRC/compare.py" >changes.txt
sha256sum -c "$SRC/results.sha256"
```
