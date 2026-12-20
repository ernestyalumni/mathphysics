# YM-N37. Registered directed normalized prediction pencil

Dependencies: N35C, N35D, N36b. Exact arithmetic experiment on their degree-one polynomial transfer on the three-face SU(2) corner, outside the production PDD graph.

Use N35D f_0,...,f_7, f_0=1, v=h f, S=int h²ff^T and C=diag(a^length), a=beta/(4(1+beta)), C_00=1 even at beta=0. Equal spatial and temporal beta=0,1/10,1/2. P=9,18, stride 1, t=P/3. Pins: all eight central sign triples and ((1/2,1/2,1/2,1/2),(3/5,4/5,0,0),(0,1/3,2/3,2/3)). There are 54 fixed pin fixtures.

Generate M_ijkl=int h² f_i f_j f_k f_l for sorted quadruples 0<=i<=j<=k<=l<=7, 990 entries. Independent source contracts by rational Haar moments through degree six per chord; CSV beta,i,j,k,l,moment, one exact rational per entry. CUDA uses 48 equally weighted nodes: eight signed axes, 24 two-coordinate points with entries ±1/sqrt(2), and 16 all-sign points with magnitudes 1/2. The orbit weights 1/6,1/2,1/3 yield sum q_i^4 expectation 1/2 and sum q_i^6 expectation 5/16. Sign/permutation symmetry and sum q_i²=1 then give all moments through degree seven. The integrands have degree at most six per chord.

For modular calculation h'=product(A'+B'q_0), (A',B')=(1,0),(21,1),(5,1) at beta=0,1/10,1/2; h=h'/D³, D=1,20,4 respectively. N=192³ int h'² f_i f_j f_k f_l is integer by the S³ Haar moment formula through degree six, and |N| <= 192³ 16(A'+B')^6. Two distinct verified primes >2^30 with 2 a quadratic residue and product >2 max|N|. Verify modular roots of 1/2 on host. CUDA CSV beta,i,j,k,l,prime,residue of N. Signed CRT and divide by 192³D^6. All 990 fractions must match independent reference.

Set A_l=C(SC)^(l−1), c_l=h(b) A_l f(b), so T_l(b,x)=h(x)c_l·f(x), Z=h(b) f(b)·c_P. The factor h(x) cancels in ratios for N35C (6): G uses h² ff^T times (c_(P−t)·f)/(c_t·f), divided by Z. J_j uses (c_(t−j)·f)/(c_(P−t+j)·f), j=1,2. For denominator g=d·f, range d0±2 sum_(i>0)|d_i| is certified. Stop if lower bound is nonpositive. epsilon=2 sum_(i>0)|d_i|/d0. Use reciprocal orders n=1 and 2: p0(g)=1/d0, p1(g)=(2d0−g)/d0², residual ≤epsilon^n and approximants positive. All resulting Gram moments use M alone. Preserve relative positive-form enclosure by N36b (1).

For each of 108 pencils check strict positivity of Ghat and of N36b (1) at q0=1/2, eta=1/50 using exact symmetric Schur pivots. A failed certificate remains unresolved. Check exact constant-mode identities m=S c_(P−t)/Z, m·c_t=1, A_j m=c_(P−t+j)/Z, A_j S c_(t−j)=c_t. Haar check Ghat=I, Bhat_j=diag(1,0,...,0), residuals zero. Output maximum outward-rounded residuals (12 decimals), constant identities and matrix certificate status. Predict all 108 pencils pass, order 2 improves nonzero residuals. A tensor comparison failure invalidates the decision.

Separately record N35C original-ring bound at degree one. The whole-period density lower factor c_ring=[(1+2beta)^9(1+beta)^6 exp(−24beta)]^P, counting 9 temporal links and 6 endpoint magnetic factors per step. Use exact rational exponential bounds to decide H <= c_ring^(-1/2)−1 <= 1/20. Predict only beta=0 passes this coarse budget. Fixed-pin pencil does not cover all pins, ordinary Wilson nonzero-coupling decision stays unresolved. No uniform spatial-size or physical-cutoff inference.

## Resource and replication decisions

Registration precedes any computations. Freeze CUDA and rational reduction. One small modular contraction per available GPU, conditional on parent coordination, fresh ym-mon and STATUS claim. Independent other-family source must match all 990 entries before relying on a result. CPU reductions bounded to 256 MiB, nice-19 one desktop core, 120 s per reader; cap hits recorded, no adaptive grid changes. Expected CSV below 1 MB. No bulk output committed.
