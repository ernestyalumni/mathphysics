# YM-R371r | Determinant, trace subtraction and thermodynamic slopes

## Result

The stated thermodynamic estimate follows from the two uniform short inputs. An error growing logarithmically in the trace tolerance would invalidate the quoted precision.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R371 at `b1517f1c`. No measurement or formal replay.

## Evidence

For each \(x>0\) the scalar function \(e^{-s}-e^{-sx}\) has constant sign in \(s\). The subtracted heat trace itself need not have constant sign. The excluded zero contributes \(1-e^{-s}\) in (4). Up to time one the image sum is controlled by a Poisson tail. Through \(b^2\) the sixth integration by parts gives \(C s/b^2\) for that sum and hence bounded log-integrated cost. At longer times the constant mode cancels. The leading determinant correction is \(2\log b\) in the reduced product convention.

At \(B=b^4\) the size term cancels three copies of that correction. Comparing the centered pressure with the common transfer slope subtracts the **same** \(T_0\) before division by the volume. The remaining error is \(O(b^{-4})\), including the slope to thermodynamic limit comparison. The simultaneous estimate requires each period to be at least \(\lfloor c_0\sqrt t\rfloor\), with fixed \(c_0,D_0\).

The Haar radial integral gives the coefficient \(-3/8\) in the one-link expansion, hence \(+9/8\) in the normalized log pressure. Unit secants applied to the raw convex pressure give the stated leading slopes. Integrating over a multiplicative interval retains the next coefficient, while taking an arbitrary pointwise derivative of the error would be unsound.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R371 | Kimi K3.1 Pro | c36ed12732d1a4362a8677bad2777aee508005404c2cdf61c66bd65c6c9768f1 | 524cfa5341939268e554575e0e0daf1da8e7654dc3bcd2f6f7e6ad88bfa734a4 |

## Not done / not checked

GAP: The proof does not check the short-cube and mixed-box inputs, identify a continuum theory, or bound the physical strip cost.

## Resume here

For a stronger energy result use an insertion estimate or a sharper regularity argument.
