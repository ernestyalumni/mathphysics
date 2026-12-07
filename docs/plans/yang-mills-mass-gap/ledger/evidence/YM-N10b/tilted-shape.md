# A smooth quadrature feature from a bounded positive measure

The blinded review's shape example can be realized as the even expectation of a bounded random variable under exponential tilting. This respects the probabilistic structure of thermodynamic integration. The construction is an abstract three-state measure. A Wilson plaquette sum has additional structure.

Let beta = 2.3467, K = 220, z0 = 0.925, b = 2 atanh(1/K), and d = 2b/(beta K). Start with values −K, 0, K and positive masses exp[−beta K(z0+d/2)], 1, exp[−beta K(z0−d/2)]. Write F(t) for the logarithm of their partition sum with weights exp(beta tX). Add the same offset c = (0.05119485−F(1)+F(−1))/(2 beta) to the three values. After the shift the log partition difference is exactly the registered model alternative. The bounds below give |c|<1, so all three values lie within the experiment's |X|≤432 range.

For 0≤z≤1 put u=beta K(z−z0). The even sum E_z X+E_{−z} X differs from 2c+G(z) by less than 10^(−170), where

    G(z) = K sinh(b)/(cosh(u)+cosh(b)) = (1+cosh(b))/(cosh(u)+cosh(b)).

Indeed each tilted logistic expectation receives a correction of at most twice K times its suppressed opposite-state weight. The total is bounded by 4K exp[−beta K z0+b]. The identity cosh(b)=(K²+1)/(K²−1) gives G(z0)=1. The profile is smooth, with G(z)≥sech²(u/2) and full real-line integral Kd = 4 atanh(1/K)/beta. Thus the unshifted log partition difference has magnitude below 0.019.

In the last stratum, of width h=0.15, write T=tanh(beta K h/4). The second moment there is bounded below by 4(T−T³/3)/(beta K h), before the negligible opposite-state correction. The mean is bounded above by 4K/[beta h(K²−1)]. After centering, this single stratum gives a **true 32-panel randomized-position standard error greater than 0.01108**. The registered maximal projected standard error at the model alternative is 0.0099654. Even noiseless measurements at the confirmation positions would retain this source of variation.

Now suppose the pilot knows the tilted expectations exactly at its sampled positions. When all three last-stratum positions satisfy |z−z0|≥0.0084, the range there is at most 2(1+cosh b) exp(−beta K×0.0084), up to twice the stated opposite-state error. Every other stratum lies at least h/2 from z0. Three observations in a range of length R have sample variance at most R²/3. The registered pre-floor shape estimate on this event is below 0.00282; it therefore reports the 0.003 floor. The probability of the event is exactly (111/125)³ > 0.7002. Actual Markov-chain measurement noise can change the pilot covariance in either direction.

This establishes, within the class of bounded positive exponential-tilt laws, that the shape-variance gate can underestimate a smooth feature by more than a factor of three in standard error at the stipulated alternative. It gives no determination of that feature in the F6 Wilson measure, and does not change any decision threshold. The script `tilted_shape.py` checks the inequalities with rational arithmetic using finite positive Taylor bounds on exponentials. Its output is `tilted-shape.txt`.
