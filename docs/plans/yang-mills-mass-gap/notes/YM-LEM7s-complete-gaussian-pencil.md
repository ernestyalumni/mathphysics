# YM-LEM7s — Independent complete Gaussian covariance calculation at n'=4

This is the optional independent computation requested in YM-LEM7's review. Source f5cc8549; earlier review 9ead618e3. Registration 36744b8ff, independently frozen source 069097667. All registered numerical comparisons pass. The solver diagonalizes the complete finite covariance pencil, rather than iterating one initial vector.

## Derivation

On a periodic fine lattice of side N=2L, use unitary Fourier transforms for link fields. Write d(q)_μ=e^{i q_μ}-1, Q(q)=|d(q)|²I-d(q)d(q)*, and P(q) for orthogonal projection perpendicular to d(q). The curvature action is Q and its covariance on the energy quotient at nonzero q is P(q)/|d(q)|². The fine zero mode is flat and costs no action.

The coarse link variable is the sum of the two fine links along its path. Hence at coarse Fourier mode k (with angle 2πk/L) the alias q_a=π(k+La)/L, a in {0,1}^d, contributes diagonal coefficient C(q_a)_μμ=(1+e^{i q_{a,μ}})/2^{d/2}. The identity C(q_a)d(q_a)=d(2q_a)/2^{d/2} shows that coarse transverse projection removes fine gauge-gradient ambiguity. The covariance on the coarse transverse quotient is
```
K(k)=P_c(k) [sum_a C(q_a) P(q_a) C(q_a)* / |d(q_a)|²] P_c(k).
```
The effective action S(k) is the inverse there and zero on the coarse gradient; at k=0 it is zero (flat mode). Inverse Fourier transformation gives the finite translation-invariant kernel S(x-y). The coarse conditioning fixes all links outside the inner touched set T'', so the conditional energy is exactly its principal submatrix S_T. The positive eigenspace removes all gauge-null directions.

For the fine conditioning, build the signed discrete plaquette coboundary independently on fine links with base in the outer cube. The exterior fine link fluctuations vanish. For each path touching the outer cube but not the inner cube, additionally enforce zero path sum. The path constraints have disjoint supports, so the nullspace can be constructed by eliminating a single remaining link or replacing two by their normalized difference. The resulting fine energy is Q_loc and the corresponding path-sum observation is C_loc. Its conditional covariance on the marks is C_loc Q_loc^+ C_loc^*. On the positive eigenspace of S_T, the squared conditional canonical correlation is the largest eigenvalue of
```
R=I - S_T^{1/2} C_loc Q_loc^+ C_loc^* S_T^{1/2}.
```
The Gaussian chaos argument of YM-LEM7r extends the norm bound on this linear sector to the corresponding Gaussian function space. The finite quotient here has the same curvature energy and gauge-null convention as the original test.

## Results

All 16 conditions (two dimensions with three offset classes, four dimensions with five classes, two collars each) were evaluated using complete symmetric eigensystems. The four-dimensional table gives squared canonical correlations.

| Number of odd offsets | j=0 | j=1 |
|---:|---:|---:|
| 0 | 0.507888381019 | 0.045920875790 |
| 1 | 0.663626016722 | 0.047126532165 |
| 2 | 0.672504433127 | 0.046276813912 |
| 3 | 0.682217568492 | 0.045929282778 |
| 4 | 0.662479779419 | 0.029085234138 |

The largest at collar zero is 0.682217568492 (rank-80 quotient, class 3), matching the original long iteration. The largest at one layer is 0.047126532165 (class 1). The two-dimensional collar-zero values are 0.500000000000, 0.750000000000, 0.732460949195; every one-layer value is zero at the printed precision. The maximum elementwise eigen-equation residual across the two conditional energies and final pencils is less than 8e-15. The smallest positive energy eigenvalues in all calculations exceed 0.11, whereas computed null eigenvalues have magnitude below 8e-15. Covariance-order checks pass with the registered tolerances. All five classes at both collars agree with the target estimates to 0.0005, including registered j0 and the short j1 runs.

This is a second independent numerical implementation and a full-spectrum check at these sizes. It removes the single-start iteration concern at the level of double-precision evidence and confirms the n'=4 numbers. It still does not supply a directed upper certificate. The eigen-equation residual checks do not include certified errors in the Fourier kernel or construction of the conditional energies. A rigorous finite-size version could enclose the small Fourier symbols using rational intervals (N=12 has algebraic roots of unity), use a rational gauge quotient and verify the covariance inequality on it via interval factorization. No claim for n'=8 or 12, for all-function layer loss, for a uniform large-size screening estimate, or for the nonlinear Wilson law follows.

Evidence: ledger/evidence/YM-LEM7s/{registration.md,covariance.py,output.txt}. Reproduce from the evidence directory with single-threaded BLAS and Python/NumPy.
