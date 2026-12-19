# YM-DS2e registered equal-radius bound check

Analytic bound committed at 248187d59 replaces the old C=β s A+(5/3)β³ M exp(ω) with C_eq=β s A+(5/3)β³ L_* exp(ω), L_*=13β/96 + (25/384+5/288+1/768)β³. Keep all other DS2 bounds, exact arithmetic, hereditary truncation and W4F geometry unchanged. The proof requires equal-norm external fields for the marginal interaction variation; the analytic note identifies those fields. No use of the refined bound for unrestricted norm variation.

Evaluate W4F at β=.3162,.317,.318,.32. Use the already frozen weights.py candidate-generation procedure, including 60 deterministic damped iterations, and bound.py exact rational upward checker with the analytic C_eq substitution only. Every final weight and checked fraction is printed. Prediction: .3162 near the threshold and may pass, .317 uncertain, .318/.32 likely fail. Strict α<1 is the sufficient condition. Failed points are retained; if timeout, report completed targets only. Any successful point beyond 49/155 extends the DS2c/d forest and tower proofs under cross-family review of all their dependencies.

Use one nice-19 desktop CPU core <30 MB, cap 60 s, no GPU. This supplementary calculation does not establish the entire-function derivation independently.
