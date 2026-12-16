# YM-R449. Exact one-cut and full-sector comparisons

The independently authored primary and Opus reducers agreed on every field in 96 oriented basic-edge records and nine final records after key alignment. They implement the ordinary cross-axis propagation independently. The Opus reader also allows an exact denominator where available and iterates to a fixed point. Those options did not change the reported endpoints here.

For case A \((c_0,c_1)=(16,1)\), the following directed lower endpoints apply on the stated finite \(\mathbb Z_2\) geometries:

| Policy | Ordinary cube ratio, \(2^4\) to \(4^4\) | Ordinary last-leg purity, \(2\times4^3\) to \(4^4\) |
|---|---:|---:|
| Unsplit collision and interpolation | 0.242321616487601 | 0.372863582819587 |
| Best one electric cut | 0.266156778660511 | 0.384708480278369 |
| All eight electric sectors | 0.266185623880107 | 0.384722377600827 |

A fixed coordinate cut performs as well as all seven single-involution choices in A and B on this dataset. Resolving all sectors gives a strict gain over one cut at each of 32 basic edges in both interacting cases. At case A's last leg, the one-cut calculation captures approximately 99.88 percent of the improvement of the full split over the unsplit calculation. The full split remains far below \(e^{-1/45}\), so the last-leg certification prediction **failed**. These endpoints do not exclude the actual seed. Case B reaches no positive endpoint for either final target. In the constant case Z every endpoint equals one.

Design 5fee47b7, primary b29fe1a5, independent 9fcfc175, exact R447 input SHA-256 d10362a5eab991378aba1cfbcbcdf90dd5ddc5c49de946eeb455d3e0d1a00471. The exact \((44,3,3)\) split, Walsh decomposition, interpolation, nonnegativity, and final-threshold arithmetic were all checked independently. The independent reader's 72 controls passed. Both reducers ran on one niced desktop CPU sequentially and the resource was released. Results are reproduced directed lower bounds for a finite-group calibration. For actual Wilson work, both the necessary neutral information and evidence at scale remain to be supplied.
