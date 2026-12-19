# YM-CMV7a — Conditional UV stage estimates for finite-window posterior variance and reverse splitting

## Proposed synthesis

Combine the paid stage bounds of R552ba, the native joint tails of R552aw and CM9, the raised-threshold local trial of R552ayr2, the convex bounds of CM7–8 and the reset-free event-reveal reduction of LEM8za. Under these paper and source hypotheses, the two UV comparison inputs of CMV7 are available with a uniform positive posterior block coefficient and superpower mesh-small averaged errors on finite physical windows, with summable physical margins. This still requires independent review of the cited mathematical chain. It does not supply the separate coarse/infrared variance premise.

Let i be an observed coarse stage and i+1 its fine input. For a stage write s=log(1/a), b_0=hatBeta and P=exp((log log b_0)^2) for the monitor. Use the actual selected calendar: by R552ba and the paid receipts in CM7, the relevant block ratio L_i, patch order J(i+1), path and clip constants and their required inverses have polylogarithmic bounds, with the explicit paid inverse-linear and width gates. In particular the ratio of inverse meshes of adjacent stages is L_i<=log b_{0,i}, whence s_{i+1}=s_i+O(log log b_{0,i}), b_{0,i+1}/b_{0,i}->1 and P_{i+1}/P_i->1. The last assertion follows by taking the difference of (log log b_0)^2. Use the actual comparable beta's from their bands, and the fixed positive noise penalty. All controls below are after a sufficiently large opening, uniformly in the later cutoff and fitting periods.

## 1. Stagewise good-domain and trial bounds

At each induced input use the R552ayr2 repair threshold z_R=P^(3/4)/sqrt(b_0)=theta/P^(1/4), where theta=P/sqrt(b_0). The lower-reference potential Phi_R-B_R has diameter d_ref with logarithm O(P^(1/3)) up to lower paid terms. Its specific relative-entropy cost is at most 2 b_i with

    b_i = Delta_i + 2 a_floor,i
                       + K_i exp(-P_i^(2/3) m_*,i),
    m_*,i=ceil((1+s_i)^2).

The first two terms have an exponential-in-L cutoff with L=ceil exp(P_i^(1/3)); the stated local coefficient/tail and paid scalar gates make them smaller than exp[-c P_i^(2/3)(1+s_i)^2] eventually, after a possible fixed decrease of c. The same holds for the third term by the K_i growth bound. The modified threshold only improves its joint count estimate. This uses the explicit R552ay rates, rather than just a qualitative superpower assertion.

At each step take enlarged finite hidden windows containing all output windows and every prospective test support of the comparison. Allow physical side at most C(1+s_i)^d for any fixed d; their site volumes are e^{O(s_i)}, including cell and endpoint margins. The packing comparison of R552ayr2 provides a local Gibbs prior trial, with its actual exterior-collar mixture, within TV

    epsilon_trial,i <= exp[-c' P_i^(2/3) (1+s_i)^2]             (1)

of the corresponding actual joint hidden/output window marginal, for sufficiently fitting periods. The factor from window volume is absorbed in the exponent. Apply root-tree gauge and the same local source tag/noise sampling to obtain the relevant augmented comparison. If the input is the bare Wilson start N=i+1, one may instead use its exact finite-range prior with an actual boundary mixture, without a signed-gas approximation. The ordinary Wilson joint curvature control R473 applies at that stage; the output intermediate curvature estimate uses the selected-history R552aw conditions.

The good fine relative log radius can be chosen u_g=5200 r_source^2 z_in under CM7/9, or the indicated equivalent polynomial-log radius, where z_in=sqrt(P_in/b_0,in) and r_source is the actual patch-size bound. The observed good coarse cutoff is the CM9 polynomial-log multiple of the comparable adjacent z_out. The resulting fine plaquette chords on the good chart are bounded by P_in^(1/2+o(1))/sqrt(b_0,in), strictly below z_R. All correction terms of the lower trial reading the free inner variables vanish if their complete read buffer is good, by R552ayr2. Its conditional prior is then exactly the truncated regular principal/additive action. CM7 also requires local coarse gauge/IMS neighborhoods, of the stated polynomial-log radius with their coarse curvatures good; include those in the buffer. The native likelihood on that buffer is the exact deterministic Min/Best smooth branch with uniform tag masses. No signed-gas logarithmic Hessian is taken on a bad field.

The CM7 bound on the local fine negative-log conditional Hessian is

    lambda_good >= beta/(48 exp(8) log^5 b_0)

with weighted row moments as there. CM8 gives the corresponding good-domain Neumann covariance decay mu>=c/log^23 b_0 and whole-marginal TV bound for comparisons of common-chart good exterior pins. These bounds apply with an arbitrary set of additional common pinned log variables by the principal Hessian restriction, and with any affected fixed tag on the deterministic branch because its mass is uniform and its prediction independent of that tag. The cited precise hypotheses must still be satisfied on the entire free-coordinate read buffer. Do not compare charts centered at different local observations across a change of pins.

## 2. Mesoscopic test scale and joint seed rates

Choose the tile side ell_i in output coarse cells large enough to dominate the full interaction diameter in fine units and all native and CM7 read margins, for example

    ell_i = ceil exp(C_ell P_i^(1/3))

with a sufficiently large fixed C_ell, under the explicit paid bounds on the R552ay cutoff and adjacent stages. Then log ell_i=O(P_i^(1/3)) and ell_i=e^{o(s_i)}. Take buffered W_B windows with widths fixed multiples of ell_i. On the event G_B of LEM8za that every fine chart coordinate in the larger window is good, compare the inner free tile marginal by changing good shell pins in a common convex chart. CM8 (9) bounds the TV by C u_g M_good/sqrt(lambda_good) times a shell distance sum, with decay exponent at least c mu ell_i (even using distance in fine units bounded below by the coarse buffer). All count and coefficient factors are bounded by exp(O(P_i^(1/3))) or polynomial in beta. Therefore the resulting epsilon_c,i of LEM8za can be taken smaller than exp(-P_i) for sufficiently large stages. No hereditary reset estimate or probability conditioned on previous common good pins is used here.

By R552aw, input and output joint curvature events at z_in and z_out have rates at least P_i^(1-o(1)) on the paid stages. At the bare Wilson end use the R473 fine joint tail at z_in, with beta z_in^2 of order P_i. CM9 supplies the deterministic all-tag bridge from these fine witnesses and the independent translated native noises to relative chart and observed coarse curvature bounds. In particular failure of a coordinate within radius u_g or failure of the required observed-good patch supplies one input curvature/noise or output curvature witness in its bounded enlarged neighborhood. A choice from a test window has at most C ell_i^4 times a polynomial-log cell/patch factor in the witness count. For distinct greedily well-separated tile windows these witnesses lie in disjoint input/output neighborhoods. The logarithm of this witness count is O(P_i^(1/3)) and the packing fraction is fixed in tile-grid units. The central noise tail at z_in has negative log of order P_i (including its Haar denominator polynomial), independent of the input field and normalized tags. Thus the actual joint tail yields the uniform effective deterministic-set bad-window rate

    r_beta,i >= P_i^(2/3)                                       (2)

after a fixed decrease of this rate if necessary. Both intrinsic bad-window indicators under common fine or tag pins and observed-bad indicators are charged using the completed actual marginals. In particular an intrinsic event may be forced by one previously fixed rough fine coordinate near a lateral boundary; it is still a genuine bad-window event under the respective completed marginal.

Set a mesoscopic physical margin

    b_i = ceil[C_b ell_i (1+s_i)^2]    in coarse cells.

Choose geometry constants C_b sufficiently large for the support expansions and protected regions. Then b_i=e^{o(s_i)} and b_i a_i is summable. Indeed for any fixed epsilon>0 it is eventually at most a_i^(1-epsilon), and the native scale decreases by at least a fixed geometric factor. The path length in tile units for a corridor of this width is at least c(1+s_i)^2. The number of possible starting tiles in a tested physical window as above has logarithm O(s_i), while the enlarged tile adjacency degree is fixed. Equations (1),(2), the epsilon_c estimate and LEM8za yield an averaged crossing error of the form

    delta_i <= exp[-c P_i^(2/3) (1+s_i)^2]                       (3)

after fixed changes of c. Under the trial comparison, pay (1) once per global bad-path type and once for conditional-TV transfer, not for each possible path. This establishes a superpower error uniformly across the later cutoff and fitting periods in the cited paper framework.

## 3. Posterior bisection and variance

Work in an ordinary finite hidden marginal Lambda^aug containing the augmented active cells needed for the fine test f and an observed output window with an additional mesoscopic halo about it. Its physical side is at most C(1+s_k)^d for initial opening k<=i. Use CMV6a's padded-tile bisection at target coarse-cell cube side u_cell, with physical side bounded below by a fixed positive number. Its overlap width may be any integer h_i<=u_cell/32 with the stated tile geometry. Choose h_i a sufficiently large fixed multiple of b_i; this is possible since u_cell is of physical order a_i^-1 and b_i=e^{o(s_i)}. The normalized padded-leaf count is unchanged, since a narrower overlap only decreases leaf sizes.

For an internal split the two exclusive complements A,B lie in a product region and are separated by at least its overlap. At common observations and all augmented pins in Lambda^aug minus that region, compare conditioning further on A with leaving A free. The added conditioning can include fine and tag variables. Explore outward from a buffered neighborhood of A with a protected B, through a corridor of width comparable to b_i and well short of the overlap. This corridor can extend outside Lambda^aug; the extra observed halo and the enlarged trial hidden interior contain it. Common lateral pins in the test windows are evaluated in the good-window events, as are all unpinned coordinates of their full buffers. If any such fine pin is rough, a false event is charged under the completed actual marginal, rather than needing an arbitrary-boundary reset. Conditional on a true event, affected tag pins are dummy uniform and the inner conventional convex comparison applies. On success the final common augmented strip globally separates the additionally pinned A from B, also through the unpinned exterior of Lambda^aug. Thus no path around a lateral edge of Lambda^aug remains. A failed crossing has the bound (3). The actual marginal of the variables in the CMV6a conditioning and both exclusive regions is a projection of the compared finite hidden/output marginal, so the TV transfer of CMV6b preserves (3).

The bisection inequality, with its exact finite-window count, now gives

    E Var(f|Y_obs) <= 24^4 E_{u_cell,aug}(f)
                                + 2 delta_i (N_T-1) O_f^2,

where N_T is the number of padded tile leaves. It is polynomial in the physical window size divided by the fixed positive physical cube side, uniformly in finer mesh. In the root-tree gauge comparison to the associated aligned fine block form P_q of CMV7, the original fine exterior of the test window is determined by augmented exterior plus the independent removed gauge variables. Gauge-invariant f ignores those removed variables. Thus E_{u_cell,aug}<=P_q by nested conditioning, including the endpoint cell margins. This proves the CMV7 posterior hypothesis with omega_p=24^-4 and a global range defect eta_p,i at most a fixed polynomial physical-window factor times (3). It is a statement about the actual averaged conditional variance, not an average of trial Dirichlet forms.

## 4. Exterior comparison for coarse updates

Use an observed coarse window Omega enclosing the fine test window Lambda and a halo of width a fixed multiple of b_i coarse cells, with all q-shift endpoint margins included. For a coarse update W_y intersect Omega of side v in CMV7, choose near fine cube V covering the aligned v+2b_i cells, and let B be the fine exterior coordinates of Lambda outside V. If B is empty there is no comparison error. Otherwise it is separated from the changed coarse observations and their support by at least a multiple of b_i. It is also that far from unobserved sites outside Omega by the chosen halo.

Given two independent conditional coarse draws on W_y intersect Omega at common outside observations, their posterior coupling only needs to match B. Begin the inward exploration from neighborhoods of the changed observed region and the unobserved exterior of Omega, protecting the set of coarse cells whose active fine coordinates determine B. Test only through their common observed zone. This can be formulated by distance collars around that protected target; B need not be connected. The margin guarantees that every test support on its chosen collar is common observed and fits the compared hidden window. Thus even coarse updates close to the observation-window boundary do not require an outward halo beyond the available observations. On success the complete common separator allows the two conditional laws of B to be coupled exactly. Sample the removed root-tree gauge variables identically in both marginal reconstructions, preserving the original fine link equality. The conditional resampling pair has each original observation marginal, so each completed fine/output marginal has the same actual law. The joint tail and trial transfer argument gives the averaged TV bound (3) on the target B (conditional on coarse A,C). Alternatively first compare the two A,A' conditionals and use convexity to get the mean TV versus the law conditional on C alone. This is the delta_(q,y) of CMV7. Nothing here claims a uniform pointwise comparison over exceptional A,C pairs.

The normalized update count v^-4 times the number of coarse cubes meeting Omega is at most a fixed polynomial in the ratio of physical window size to physical cube side. Hence the total Delta_i of CMV7 is again superpower small with rates (3), up to that physical-window polynomial. Near cube side enlargement is exactly u=L_i(v+2b_i), so the physical side ratio is 1+2b_i/v. Observation halos and the successive physical cube side additions can be chosen with total width bounded by a convergent sum of b_i a_i; the reverse coefficient losses telescope as in CMV7.

## 5. Remaining independent premise

Under the cited paper and paid-stage hypotheses, Sections 3–4 provide the finite-window posterior block coefficient and averaged exterior independence required by CMV7, with uniform stage bounds for sufficiently late weak stages. This removes the need to posit arbitrary actual fine-pin mixing or deterministic induced resets in those UV comparisons.

It does not provide the coarse initial variance inequality (CMV7 (5)) with a uniform positive coefficient on the required increasing physical windows. Nor does it prove that errors accumulated from a fixed earlier stage can be discarded at arbitrarily fine openings. A sum of explicit superpower errors beginning at a sufficiently fine starting opening is uniformly controlled by the displayed rates; a fixed positive defect from earlier steps is a separate matter. The reverse variance recursion and all spectral implications remain conditional on the corresponding infrared/coarse variance and defect controls.
