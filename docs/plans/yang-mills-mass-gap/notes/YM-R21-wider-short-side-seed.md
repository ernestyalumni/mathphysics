# A wider full-trace seed for the F03 conditional lattice gap

**Kernel-checked conditional theorem.** For four-dimensional rectangular boxes with the directional transfer trace specified below, it suffices that every one-short-side cost at one size n be at most **1/45**. The previous F03 threshold was 1/80. At most five dyadic enlargements reach the previous threshold, giving a lattice energy lower bound of log 2/(32n) on the ensuing sequence. Independently, an upper bound of **1/90 on the complete excited trace** at the original size suffices. The previous simple sufficient trace bound was 1/160. These are larger allowable seeds in exchange for a weaker guaranteed rate.

The kernel declarations are `YMFormal.transfer_gap_of_wide_seed` and `YMFormal.transfer_gap_of_excited_seed`. Let F be the log partition function on positive rectangular boxes. For each box x and direction i assume a nonnegative, summable spectrum with positive top eigenvalue, all eigenvalues at most the top, and

    F(x with side i replaced by t) = log Σⱼ λⱼᵗ      for every positive integer t.

The other three sides are held fixed in this identity. It covers the same spectrum at t, 2t and 4t; different transverse boxes may use different spectra. Write κᵢ(n)=2F(n along i, 2n in the other directions)−F(2n on all sides). If κᵢ(n)≤1/45 for every i, let m=2ᵏ·32n. On the transverse cube of side 2m, for every nonleading eigenvalue,

    (λⱼ/λ₀)^(32n) ≤ 1/2,        k≥0, j≥1.

No ordering of the excited labels is required. A positive ratio gives −log(λⱼ/λ₀)≥log 2/(32n). The inequality includes zero eigenvalues. The separate declaration `YMFormal.z2_all_ratios_of_wide_seed` instantiates the trace hypotheses with the repository's finite four-dimensional Z₂ Wilson transfer model. For SU(2), using the kernel result still requires identifying the directional Wilson traces and establishing the stated seed uniformly at a size with n a_lat bounded. If the seed holds with n a_lat≤L, the associated physical rate candidate is log 2/(32L). The continuum vacuum limit and its identification remain separate.

## Why the one-direction estimate improves

For nonnegative summable weights uⱼ=λⱼᵗ set S=Σuⱼ, Q=Σuⱼ² and W=Σuⱼ⁴. At a finite truncation E=S²−Q≥0. Adding a new weight x changes E to E+2Sx. The change in the expression E²−2(Q²−W) is exactly 4E x(S+x)≥0. It starts at zero, so

    2(Q²−W) ≤ (S²−Q)².

Pass to the countable sum using summability of the three moment series. Positive powers of a bounded nonnegative trace-class spectrum are summable. Since P(t)=Q/S² and P(2t)=W/Q², division by Q² gives

    2[1−P(2t)] ≤ [1/P(t)−1]².

Every two-state spectrum attains equality. Once two positive weights are present E>0, and adding a third positive weight makes the slack strict. The statement in `YMFormal.successive_purity_collision` covers the whole spectrum. The [integer control](../ledger/evidence/YM-R21/check_collision.py) checked 6,561 ordered quadruples; the 417 equalities were exactly those with at most two positive entries. [Output](../ledger/evidence/YM-R21/collision-controls.txt).

Let p=−log P(t). For 0≤p≤3/16 the checked exponential remainder gives exp(p)−1≤(221/200)p. Set q=P(2t)>0. Then 1−q≤((221/200)p)²/2, in particular q≥0.978. Using −log q≤1/q−1 yields

    −log P(2t) ≤ (5/8) p²,       0≤p≤3/16.

The original bound (29/50)p² is tighter on p≤1/9. We retain it for the three transverse enlargements and use the new estimate only for the last, larger input.

## Reusing the rectangular induction

The original F03 swap step takes a common bound A on a class of boxes to 2A+(29/50)A² as long as A≤1/9. Starting with κ≤1/45, three successive bounds are (2013/1000)κ, (408/100)κ, and (838/100)κ. The first two intermediate inputs are below 1/9. The third result is below 3/16, so its final time doubling costs at most (5/8)((838/100)κ)²≤44κ². This gives the checked recurrence `YMFormal.wide_box_short_recurrence` for the enlarged box, in every direction.

Starting at 1/45, upper bounds after each step are 0.02173, 0.02078, 0.01901, 0.01591 and finally ≤1/80. These decimal bounds are exact rational upper bounds. The third can be tightened to 0.01900 since 44·0.02078²=0.0189995696. The displayed sequence retains the verified conservative bounds. The fifth bound follows from 44·0.01591²=0.0111376364<1/80. Apply the original F03 theorem at scale 32n. If the original size already satisfies 1/80, its stronger rate log 2/n is still available.

The full excited sum sₙ=Σⱼ₌₁∞(λⱼ/λ₀)ⁿ satisfies κ≤2log(1+sₙ)≤2sₙ. Hence sₙ≤1/90 suffices. Subsets of states, fitted correlator bands, or a point estimate with a statistical error do not supply this upper bound. The larger analytic threshold does not change any existing numerical pass/fail decision. For the separate conditional-information route in R13 the paper bounds κ≤2I and I≤Σ Eδⱼ²/8 would now ask for I≤1/90 or Σ Eδⱼ²≤4/45. Those distributional estimates remain unproved for the weak-coupling Wilson trajectory.

**Verification scope.** Neon independently submitted a kernel-accepted finite collision proof, and Kimi submitted the accepted small-exponential estimate used in the module. Codex integrated the countable sums, transfer identity, box induction, dyadic passage and Z₂ instance. The full proof file draws on the existing F03 lemmas without altering them. [Lean source](../formal/YMFormal/CollisionSeed.lean) · [Strict receipt](../ledger/evidence/YM-R21/lean-audit.txt).

One documentation discrepancy in the preceding F03 file is purely numerical wording: the comment on the exponential lemma at line 37 says 10577/10000, while its statement at line 39 and its use at line 71 both use 10578/10000. The new proof uses the existing checked 29/50 theorem at the first three steps.

## An exact finite gauge test between the thresholds

**Reproduced finite computation.** On the spatial 2×2×2 Z₂ cube, time periods one and two, tree gauge leaves 17 free binary links and 131,072 spatial orbits. The n=1 short-box costs are identical in all four directions by symmetry. For t=exp(−2β)=121/128 and 122/128 the all-state costs are approximately 0.01907297 and 0.01387997. Both lie strictly between 1/80 and 1/45. Thus the new test accepts concrete isotropic four-dimensional finite gauge parameters for which the old threshold is exceeded. These examples have finite gauge group and n=1, including repeated link incidences on the short side.

For a tree-gauge orbit x let S(x)=t to the number of negative spatial faces, and K(x) be the temporal weight averaged over all site gauges on that orbit. The transfer matrix in the normalized orbit basis has entries proportional to √S(x) K(x⊕y) √S(y). Its one-period trace is proportional to K(0)ΣS(x). Its two-period trace is the corresponding squared normalization times Σₓ,ᵧ S(x)S(y)K(x⊕y)². The XOR Fourier transform evaluates this last double sum exactly as the sum of the squared Fourier coefficients of S times the Fourier coefficients of K², divided by the orbit count. The entire trace ratio is rational at the registered t. Independently of decimal logarithms, 1−P≤−log P≤1/P−1 certifies the side of each threshold for all 17 grid values. For example, at 121/128 the rational bracket is contained in (0.01889,0.01926).

The Fourier method matched 18 dense-matrix partition functions and 15 direct raw-link sums on smaller geometries. The arithmetic checks and the mathematical identification of the cube computation with the transfer trace are separate from the Lean proof of the conditional theorem. [Grid design](../ledger/evidence/YM-R21/z2-cube-design.md) · [Exact calculation](../ledger/evidence/YM-R21/exact_cube.py) · [All 17 values and exact purities](../ledger/evidence/YM-R21/cube-grid.tsv) · [Independent normalization controls](../ledger/evidence/YM-R21/cube-controls.txt).
