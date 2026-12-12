# YM-R165 release input

Starting after YM-R134Lr module 29, expect ConvexAxis (six named reports), Spatial (four) and Density (four) in this order, with the three ordinary axioms in each new report. Require 32 source hashes, 85 checked statements and exact termination. The verifier contains the frozen SHA-256 values. The replacement-axiom control changes the wilson_rectangle line. The other controls and the stopping rule are in tasks/YM-R165.md. Use the same pinned image and staging procedure as YM-R134Lr. A failed release is evidence to record, never a pass.

During incremental proof development one reversed factor order blocked a rewrite. Its missing dependency consequently blocked two imports. The corrected proof compiled and a redundant tactic separator in the final file was removed after the linter warning. There were no changes to the design or the predicted inequality.
