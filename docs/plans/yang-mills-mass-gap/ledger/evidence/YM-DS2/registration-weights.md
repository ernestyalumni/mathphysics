# YM-DS2 weight optimization addendum

The previous registered run established W4F α<1 at β=.31 but at β=.3162 with partner-Perron weights obtained α≤1.013005051. This addendum targets β=.3162>49/155 with weights for the actual hereditary upper function, rather than the ordinary partner matrix. It also checks β=.318,.32,.325 as stretch tests.

Use the frozen bound.py geometry and exact coefficient calculator from e79cfaeb1, with the theorem in e55f7c0c2. For positive weights w define F_k(w)=Σ_B max_{Q⊆B} β Σ_{i∈Q}a_i K_i(Q)/6, before dividing by w_k. This map is homogeneous and monotone since equation (1) is a linear positive form for each eliminated site, with minima over eliminations and maxima over truncations. No theorem about iteration convergence is required.

For each target β, initialize by the previous positive integer partner-Perron weights. Generate approximate weights by 60 applications of w_new=.5 w+.5 F(w)/max F(w), renormalizing w to max one after each iteration. These floating computations only propose weights. Round each to a positive integer at scale 100000 and apply the original exact rational outward-rounded checker at the target β. Every final weight and exact upper fraction will be printed. A successful point requires independently computed exact row maximum <1. Failure only means the sufficient bound with these weights did not pass. Prediction: .3162 likely passes but uncertain, .318 near threshold, .32/.325 likely miss. If the run is stopped by the cap, completed targets only are reported.

Use one nice-19 desktop core, <30 MB, no GPU, maximum 60 s. No new proof target is introduced for the coefficients or the already-reviewed geometry. Cross-family review remains required for the new point.
