# LEM8h exact alias control registration

Date: December 19, 2026. Proof pin `520477e31`; the present control is supplementary and cannot replace the uniform analytic proof. Resource: one niced CPU process, pure Python modular 6-by-6 blocks, less than 50 MB target working memory. No GPU. The proof and this design precede all runs.

## Design and predictions

Use L=2 total blocking. For each of the 16 choices theta_j=0 or pi in four dimensions, the normalized cell alias roots are r_n,j=(-1)^n_j for theta_j=0 and i(-1)^n_j for theta_j=pi. Thus all alias matrices are Gaussian rational with simple denominators. Perform exact arithmetic in two finite-field reductions p=65537 and p=257 with square roots of -1 equal to 256 and 16, respectively; use inverse roots explicitly for the conjugate-transpose coefficients. A failed inversion is unresolved and must be reported rather than treated as proof failure.

For each theta and prime:

1. Derive C_n from the total flux map and V_n from the total link map independently, and test C_n D(q_n)=D_c(theta) V_n for every alias. At theta=0, C_n P(q_n)=0 for all aliases.
2. Build the graph projection by the low 6-by-6 Woodbury inverse I+A P_H A* from LEM8h, and independently build the direct constrained projection P_f-P_f C*(C P_f C*+I-P_c)^(-1) C P_f.
3. Compare all 16-by-16 alias blocks (6-by-6 entries) of the two projections, check zero coarse map on every block column, and check projection trace 45 in both zero and nonzero momentum. No float tolerance.
4. As a negative control omit a longitudinal d_L factor from the flux coefficient, keeping the correct link map; at least one nonzero momentum cochain identity must fail. Flip the sign of the graph low/high blocks for a nonzero momentum with nonzero high couplings; at least one coarse-zero identity must fail. Count failures of both controls, with no expectation of a particular total.

In a separate rational calculation check the one-dimensional Whitney indicator overlap and hat averages for L=2,4,8,16,32,64: exact means over block starts at each of offsets -1,0,+1 must be 1/8,3/4,1/8. This tests the four factors of C_L J_L=T in both longitudinal and transverse directions.

Predictions: all enumerated positive-control identities and all twelve groups of Whitney means pass; both negative controls are detected. A mismatch must be diagnosed and the distinction between a formula error and the finite-field reduction made explicit. Exact two-prime agreement is an arithmetic control, not an independent model-family reduction; it is not relied on for the proof pending separate review.
