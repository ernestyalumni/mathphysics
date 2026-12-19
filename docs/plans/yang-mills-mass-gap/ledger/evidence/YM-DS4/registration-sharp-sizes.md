# DS4d sharper size arithmetic registration

Analytic pin 8fc09581a. This supplements exact DS4c endpoint size outputs at 07e7bc90b, not an endpoint search. Use the same conservative alphas, weights, ell, exact K0 and Kell and q as the DS4c registered sizes script. Find the integers r0 and s* by exact rational power inequality using q and the stated cutoff thresholds, with epsilon_l=ell. Recompute exact far shell moments S0..S3, layer deficit, and j from DS4c. Choose even N meeting the fiber threshold 198K0 and layer threshold S+2j-1+8j/(.19)^2; enlarge by monotone search only if R/N^4 from DS4d (1) exceeds 18. Verify exactly Cf<=1.1, R/N^4<=18, delta<=.19², epsilon_c<=.01, eta²<=.792. Prediction: sufficient N below one million at both endpoints, with W4F .37 below 300000. Keep any discrepancy.

Tiny one-core exact arithmetic, no GPU; fresh ym-mon and claim/release. No new source/model-family review is claimed by calculation.
