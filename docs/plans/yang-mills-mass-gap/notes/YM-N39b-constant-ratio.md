# YM-N39b. Complete normalized 47-state control with directed constant ratios

## Result

On the N38e temporal degree-two, spatial degree-one SU(2) open corner, the complete 47-state normalized prediction pencil passes at all 54 registered pin/period/coupling fixtures and both trial q0=1/2 and q0=1/15, with additive defect eta=1/50. The exact constant-mode identities also pass throughout. The entire 108-row decision and ceiling stream from the independent Grok Mac reader equals the Codex desktop reader byte-for-byte. All nonzero-coupling full-ring degree-truncation bounds fail the registered Hellinger budget; Haar passes. The constant-ratio method reuses an already verified Gram and charges the numerator and denominator errors explicitly.

## Labels

**Verified** exact finite arithmetic control with independent cross-family reduction. The relative positive-matrix enclosure is the algebraic inequality detailed below. No uniform physical-volume claim is inferred.

## Evidence

Registration 05cef8424, frozen desktop source 4b099fbb2. Full raw 47-state spatial Gram from N39 93fe015d9, and input raw features/norms from N38e. The raw physical electric coefficient C_i is the eigenvalue product divided by raw Haar norm squared. Every reduced temporal power is computed by A_l=C(SC)^(l−1), on the original time ring. The reduced kernel T_l(b,x)=h(x)c_l·F(x), with c_l=h(b) A_l F(b), cancels the positive spatial half-weight h in each normalized bridge ratio.

Let r be the ratio of the constant coefficients of the numerator and denominator. If their relative ranges are 1±epsilon_num and 1±epsilon_den, then the relative error of this approximant compared to the true ratio is at most

    delta=(epsilon_num+epsilon_den)/(1−epsilon_num).

Indeed r/(actual ratio)=(1+e_den)/(1+e_num) with the indicated error ranges. Positivity and integration against an arbitrary squared feature combination show that the approximate constant-ratio Gram is within (1±delta) times the exact Gram in Loewner order. Write these r and delta for G,J1,J2 as r_G,r_1,r_2 and delta_G,delta_1,delta_2. The exact approximate matrices are Ghat=(r_G/Z)S and Jhat_j=r_j S. Thus Bhat_j=Z r_j A_(2j). The N36b full sufficient pencil divided by r_G/Z is

    Q = (q0+eta)(1−delta_G) S
        −r_G[(1+q0)r_1/(1−delta_1) S A_2 S − r_2/(1+delta_2) S A_4 S].

The registered sufficient strict PSD check uses floor(2^80 Q) entrywise and subtracts 47I. The error of entrywise rounding is bounded in operator norm by 47 before rescaling (row-sum bound), so the resulting integer matrix is a Loewner lower bound for 2^80 Q. Exact integer Sylvester pivots are strictly positive for every fixture. The exact Ghat is strictly positive by positive scalar multiplication of the N39 verified S. The proof charges both numerator and denominator, so the resulting estimate uses the full 47-dimensional span, not a rank-restricted Ritz test.

For both q0 values the largest directed upper ceilings over the registered pins and periods are:

| beta | delta_G | delta_1 | delta_2 |
|---|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 1/10 | 0.000000218103 | 0.000000218104 | 0.000004717973 |
| 1/2 | 0.000392695530 | 0.000392983636 | 0.002409524472 |

All 108 sufficient certificates passed, along with the exact constant identities. The independent Mac and desktop CSVs have identical SHA256 abc2097e73c03223e5cce01cd328f19699c4e077c36125769177ce7366df8984. See `ledger/evidence/YM-N39b/result.md` for exact input hashes and command.

The registered whole-ring truncation bound counts the nine degree-two temporal factors and six degree-one endpoint spatial factors per elementary step. The Hellinger budget 1/20 passes all 36 Haar rows and fails all 72 nonzero-coupling rows. These are coarse bound decisions (a failed budget does not determine the actual Hellinger distance).

## Not done / not checked

The constant-ratio computation is a complete finite normalized polynomial-law test at nine fixed pins, two periods and three couplings; it is not a numerical evaluation of every pin or of the untruncated Wilson law. The directed errors include the approximated numerator. Higher-order integration can reduce the errors by retaining that numerator exactly in a positive degree-eleven cubature, as designed separately. No physical volume, running coupling or continuum gap conclusion follows.
