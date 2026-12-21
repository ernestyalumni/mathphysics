# D0d exact 99-row invariant interpolation preflight

Parent paper `f0c113d6d1f6df4a03be64a2e78228ae15c2c0ea`, `notes/YM-N41D0d-cap-one-invariant-chart.md`. This stage selects a deterministic rank-99 table of realizable rational ancestor rows. It neither evaluates any physical cap-one moments nor forms a signed row cover. The rank reader is frozen independently of the separate validation reader before any run. The extraction stage uses the sealed table only after both rank checks agree.

## Immutable basis, grid, and rank-selection rule

Use exponent tuples `(a1,a2,a3,p,q,r,omega)` in ascending lexicographic order, where scalar/pair exponents range through 0,1,2 and omega through 0,1, retaining exactly the weighted multidegree ceilings in paper equation (1). Expect 99 columns, 85 even-in-omega, 15 of degree at most one per chord. The invariant values use scalar components a_i, vector dot products p=v1·v2,q=v1·v3,r=v2·v3, and omega=v1·(v2 cross v3). Every selected input is checked for unit quaternion norm.

The grid is the paper's plus-sign chart: parameters in lexicographic order `(s,u,v,w,z,h)`, with s and v drawn from [0,1/4,1/2,3/4,1] and u,w,z,h from [-1,-1/2,0,1/2,1]. Grid index is zero-based from this 5^6 Cartesian product. The three stereographic groups (s,0,0), (u,v,0), (w,z,h) map to x=( (1-|t|^2)/(1+|t|^2), 2t/(1+|t|^2) ); the map gives unit quaternions for all grid points without infeasible Gram configurations.

Use primes 1000003 and, only if rank fails, 1000033, in that order. Check primality by trial division and denominator invertibility. Starting with no pivots, reduce each candidate row modulo the prime using the previously normalized rows in order of insertion, then choose the first nonzero column of the reduced row as its pivot. Select this grid row precisely if it increases rank; normalize the pivot to one. Stop at rank 99. If both fixed primes fail, the frozen stage is unresolved and preserves the diagnostic; no change of grid or extra prime during this run. The rational rank is guaranteed by the paper; equality of the independent deterministic selections is the preflight goal.

## Exact check and outputs

- `basis.csv`: `column,a1,a2,a3,p,q,r,omega`, ordered 0-based columns and integer exponents, 99 rows.
- `points.csv`: `row_id,grid_index,s,u,v,w,z,h,x12_0,x12_1,x12_2,x12_3,x13_0,x13_1,x13_2,x13_3,x23_0,x23_1,x23_2,x23_3`, 99 rows, sorted selection order with zero-based IDs and exact rational fields formatted by Python Fraction (integer or numerator/denominator). Each row is evaluated independently in exact rational arithmetic and must reproduce its modular row.
- `matrix.csv`: `row_id,c000,...,c098`, the exact rational 99-by-99 matrix evaluated at the selected points, with the same Fraction format.

After saving these outputs, multiply each exact matrix row by the least common multiple of its denominators. The resulting integer matrix is passed through fraction-free elimination with explicit exact-division checks and row pivoting. The exact determinant must be nonzero, and its residue modulo the selected prime must agree with a separate modular determinant of the integer matrix. Reconstruct three fixed integer coefficient vectors v_j=(-1)^j(j+1), the first coordinate unit vector, and the last coordinate unit vector from their exact matrix products via augmented Bareiss elimination and exact rational back substitution. All reconstructed coefficients, exact residuals and one held-out rational chart point must match perfectly. This exercise checks the rank and reconstruction mechanics independently of any physical contraction. It does not sample or claim sign values. Print selected prime, rank, last grid index, determinant residue, full exact integer determinant and control outcome.

## Execution bounds and decision

Freeze this source and a separate independent rank reader before execution. Claim a single low-priority CPU after fresh `ym-mon -1` sample. Use 300 s wall and 512 MiB address-space bounds:

    (ulimit -v 524288; timeout 300s nice -n 15 python3 -B d0d_rank_selector.py --points POINTS --basis BASIS --matrix MATRIX)

Use three new file paths on the mounted Expansion drive, retain exact CSVs, logs, exit status and SHA256. PASS requires rank 99, all own exact controls, and exactly matching basis, ordered selected indices and rational point/matrix values from the independently frozen rank reader. If numerical resource bounds or exact controls fail, preserve output and report UNRESOLVED. The moment extraction and bounded signed cover will have their own registrations; no moment data will be acquired before the distinct independent extraction source freeze.
