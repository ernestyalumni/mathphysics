# YM-R552bgr — Independent same-family finite-size algebra audit

**Verdict:** REVIEW accept of R552bg 2e48ace1c Sections 2–3 and R552bh 6427e0af8 Sections 2–3, conditional on the stated actual-law trial approximation, local patch variance, finite-range locality and remaining central variance premise. The overlapping extension R552bi fcfc36dee requires the corresponding widened complete factor supports.

## Weighted patch algebra

For A_b=sum_i w_(i-b) Q_i, the output has zero conditional mean given the exterior of I_b. Completing the square against the conditional centered input yields the lower estimate in (3) by choosing a=g S_1/r^4. Each interior cell appears in r^4 translates even near the overall boundary because every integer translate with nonempty intersection is included. Hence the coefficient S_1^2/(r^4 S_2) is correct. The patch variance defect is paid once for each translate under the actual induced collar mixture. Its boundedness is needed for the finite-window TV transfer.

The one-dimensional overlap at displacement two is 2c^2-1+2(1-c^2)/(r+1). For an independent check, at r=3 the weights are (1/sqrt(2),1,1/sqrt(2)), and the overlap is 1/4, below c^3=1/(2sqrt(2)). For general r, factoring the difference reduces the inequality to c^2/(1+c)<=1-2/(r+1), valid since the left side is at most 1/2 and r>=3. The sine sequence has centered interval superlevel sets, so overlaps decrease with absolute displacement.

At max-distance at least two the conditional factors of disjoint cells separate, giving commuting projection pairs and nonnegative G_d. Subtracting c^3 times the unweighted square leaves directed offsets 8,24,32,16 for the four central types. The j=4 coefficient is negative and requires the lower Cauchy bound on G_d. The penalty factor 59 follows from 3+16+24+16. No additional factor two is needed.

This calculation is a weighted finite-size estimate in the tradition of Knabe-type bounds. Its new model-dependent value would need to come from verified physical-size local patch inequalities.

## Interior-only comparison

The R552bh active-box evolution uses only kernels whose full interaction read supports lie inside the larger box. The evolved primitive and its shifted difference are independent of the external pins as functions. For an interior update, conditioning on the rest of the larger box makes its kernel independent of external pins, so the same update is used in the mixture law. A boundary-truncated local patch misses the supported evolved input when J is sufficiently large for fixed r, making its conditional variance and local energy zero.

For the residual equation u'_t=-A_xu_t+e_t, the derivative D'_t=-2||A_xu_t||^2+2<A_xu_t,e_t> and mixture-centered variance derivative W'_t=-2D_t+2<E-centered u_t,e_t> give the recorded errors. The positive rate follows only after the separate subexponential-cost free variance assumption at each fixed tolerance. Limits must keep J,t fixed before the cutoff and period returns and before opening k increases. Under that order the finite-volume TV and patch defects vanish and the omitted boundary term has the displayed exponential estimate.

## Control and boundary

Applying this algebra to independent cells and a function of one cell gives equality between D, the unweighted generator square and the normalized weighted patch sum. It checks the normalizations. A chain with nearly persistent rare modes can have the generator energy inequality with a vanishing oscillation defect but retain nonvanishing central variance. The central variance input is therefore indispensable. For the overlapping extension ensure cells at stride distance two have a positive separation larger than the full trial interaction diameter; with width n+floor(n/2) the separation is of order n/2, so an eventual d_k=o(n) suffices.

The missing physical input remains the actual local patch gap above the explicit threshold and the avoidance of persistent central fluctuations under the specified returned law. No numerical result or continuum gap is asserted.

## Literature

See S. Knabe, *Energy gaps and elementary excitations for certain VBS-quantum antiferromagnets*, Journal of Statistical Physics 52 (1988), 627–638. D. Gosset and E. Mozgunov, *Local gap threshold for frustration-free spin systems*, arXiv:1512.00088, derive the inverse-square local-gap threshold for weighted comparison in 1D and extend the approach to 2D. *Finite-size criteria for spectral gaps in D-dimensional quantum spin systems*, arXiv:1902.07141, explicitly uses flexible operator Cauchy–Schwarz in arbitrary dimension. These sources establish the general finite-size method. The conditional, pinned heat-bath implementation and return-dependent variance premise here require their own proof. No novelty claim for the scalar Knabe method.
