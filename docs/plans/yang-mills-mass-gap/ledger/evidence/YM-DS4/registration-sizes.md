# DS4c exact conservative size arithmetic registration

Proof pin b96ee6128 and exact endpoint result a97554ede. Evaluate the explicit full comparison (1) and sufficient large-cube conditions (2). For universal .32 use alpha=983/1000, zeta=1, ell=1/200. For W4F .37 use alpha=965/1000, zeta=27/20, ell=3/250. Verify the exact endpoint alpha bounds, W4F printed min/max weights and T=max refined t_h using the existing exact coefficient routine. Endpoint values of beta are exact rational.

Use upper exp(x)<=1+x+x² for every nonnegative x involved (all <=1), and upper q=e^(-ell)<=1/(1+ell). Compute S3(q)=(1+4q+q²)/(1-q)^4-1 and the exact rational upper bounds on K0,Kell,Sell,R tail threshold. Find an integer j with Kell q^(j-1)<=1/100 by repeated rational comparison, and N an integer ceiling of the four thresholds in (2); round it up to even if necessary. Verify C_F<=2, R/N^4<=21, layer loss <=1/10000 and rho_bar<=.02 (using the already verified epsilon). No floating-point decision. Report the approximate scales and certified N; they are intentionally conservative, not numerical simulation targets.

Prediction: positive comparison denominator at both endpoints and finite size certificates, with K0 below 200, R-tail threshold on order at most 10^16, and Sell below 10^8. A failed check is unresolved. Tiny one-core calculation, no model rerun or GPU; fresh ym-mon and claim/release.
