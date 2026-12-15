# L2c. Equal-coupling Wilson ratios with measured exits

## Comparison and decision

Hold all of [L1b](../isogap/design.md) fixed except for
the boundary statistic, integer error allowance and
interior radius R. Use only [L2b](../onehop/design.md)
files that pass the three-way checks. Measure all ten
equal beta values and all 28 paired degree and maximum
twice-spin cuts per value, at R=24,28,32. The first
target is a strict upper bound below one at 2.3898,
where the L1b path cost at d=20,J=4 nearly equaled the
vacuum Rayleigh value. Before reducing any L2b spectra:

* Predict an upper endpoint below 1/4 at 2.3898 for
  at least one R and below one at 2.5. Test 2.75, 3
  and 4 as stress cases. Expect the outer D allowance to
  preclude a positive lower gap result at 4 on these cuts.
* At R=24, require all finite matrix statistics and
  direct D costs to reproduce L1b exactly. Predict the
  charged exterior path norm at d=20,J=4, beta=2.3898
  to decrease by at least a factor of four. Measure
  how often the ratio decisions change for each of
  1, 1/2 and 1/4, and report both improvements and losses.
* At R=28 and 32 compare the same ten couplings, record
  the minimum upper ratio (tie order N, d, J), maximum
  lower ratio and interval intersection including L1b.
  Increasing R changes the approximant and the error.
  Do not assume the rounded bounds monotone. Report
  negative results. Interval inconsistency is a failure.

## Operations

L2b writes 82 pairs per representative. Check and discard
the zero pair at step zero, leaving 81 pairs at steps
1 through 81. Use the exterior norms of \(C_R A_R^k\)
indexed by k=step−1. L2b checks the old exterior basis
ordering against L1a in the file after reindexing, so
the old orbit lists on the original 30,388 states give
all row and starting multiplicities. Use the very same
omitted-D bound as in L1b, including balancing above
24, irrespective of the internal R.

Keep the two independent L1b statistics programs including
the Kimi via Pi program with memory-mapped columns.
Use the same legacy graph and orbit metadata, and read
from separate RTX and ARM64 values. Each reader must
check or skip the extra pair explicitly. Require exact
bytewise agreement of all 180 integer fields before
making ratio decisions. Check the first 18 statistics
against L1b at R=24 and the first six at every R.
Require the first F and O to vanish since a single
hop from degree at most 20 cannot leave degree 24.
Check F and O zero when \(d+4(k+1)\le R\).

Apply L1b §§3–4 with the same \(Q,H,C,B_2,Y\), tails
\(T_j\), m at k=0 exactly zero, and the following changes:
\[
 E_{\rm num}=\lceil z_R\sqrt{B_2}/Q\rceil+4,\qquad
 m_k=\min\big(H,\lceil\sqrt{O_k^*/48}/Q\rceil
          +\lceil(c_R k+h_R)\sqrt{B_2}/Q\rceil+2\big)
        \quad(1\le k\le80).
\]
Use the triples \((c_R,h_R,z_R)\) from L2b. Keep the
formula also at the additional forbidden zeros for
\(k>0\), to avoid changing the comparison in other ways.
Keep the same independent ungrouped F and zero-path
controls. The latter is invalid for conclusions. The
path argument still uses the **full** middle power.

Require agreement of the two L1b interval reducers
with the exact constants above before reporting any
gate. Transcribe all 840 resulting rows with R clear
from the file or index. Check every interval against the
other cuts for that beta and require the ungrouped and
zero-path ordering as in L1b. At fixed cuts compare
which gate decisions change from the earlier L1b
calculation. Any failed check requires recording and
explaining the failure before reuse. Run low-priority,
single-core CPU reductions after source registration,
machine availability and claims. No volume scaling or
continuum interpretation.
