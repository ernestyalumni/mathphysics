# NA1r exact finite-state fork-bracket control

Register before acquisition. Primary mathematical derivations in the associated note. Independent reader generated from distributions and sampling procedures only, without primary program/results. One CPU slot per reader, <=128 MiB, <=60s, fresh resources and claim/release. Use exact rational arithmetic, no tolerance. No Wilson measurements in this calibration.

For finite stationary distribution pi, Markov matrix K and f, compute exact expectations (including all replica randomness) of V=Var_pi(f), D_t=E[(f(X)-f(Y))²]/2, L_t=E[(f(Y1)-f(Y2))²]/2 with independent paths from same X, and U_t=E[(f(X)-G1)(f(X)-G2)] for two independent paths initialized at a deterministic outside-only state. Predict L_t<=V<=U_t in all valid rows and exact residual identities.

Fixtures:
1. Two independent fair bits A,C, f=(A+C)/2, transition independently resamples A, retains C with probability lambda=999/1000 otherwise resamples C; pi uniform, start G paths at (0,0). t=1,10,20,50. Predictions V=1/8, D=(2-lambda^t)/16, L=(2-lambda^(2t))/16, U=(2+lambda^(2t))/16; D_20/V<=.51, relative growth (D_20-D_10)/D_20<=.01.
2. Three uniform states, f=1 on 0 else 0, cyclic move to i+1 mod 3 with probability 1-eps and reset uniform otherwise, G paths from 0. t=1, eps=1/10,1/2,9/10. Predictions V=2/9,D=(3-eps)/9,L=(2/9)(1-(1-eps)^2), U=2/9+(1-eps)^2/9.
3. Conditional two-state pins B=0,1 of probabilities 1/4,3/4. Conditional pi_B(X=1)=1/4,3/4 respectively; f=X. K_B retains with probability 2/3 else independent pi_B. G paths start at X=0. t=1,3. Report each pin and weighted average. V=3/16; D=(1-(2/3)^t)V; L=(1-(2/3)^(2t))V; each U=V+[(2/3)^t pi_B(1)]². Weighted U equals V+(2/3)^(2t)*7/16.
4. Mutations: f=constant 1/2, G1 fair bit and G2=1-G1 give U=-1/4<V=0. For fair X and f=X, let G1=G2=X, U=0<V=1/4. For pi(1)=1/10 and f=X, noninvariant uniform reset gives L=1/4>V=9/100. All are expected to violate the corresponding independence/invariance hypotheses and bounds.

Primary and independent readers output exact values by case and all predictions including mutation failures, freeze sources independently before execution. Compare every reported exact rational value, not merely sign. Successful controls certify only these finite-state arithmetic identities. No inferential claim about actual inner-chain error or any continuum quantity.
