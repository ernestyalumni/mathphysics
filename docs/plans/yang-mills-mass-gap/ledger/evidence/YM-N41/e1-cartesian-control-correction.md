# E1 Cartesian control-only correction and frozen prediction

Independent E1 source 20a62b83a produced all 54 raw exact rows before
exiting status 1 at the additional K1 assertion that separately rotated
collinear and crossed inputs have identical U0. The initial CSV SHA-256
is a9a273dfa5c23ed3df4285a15cb8c016aaedd9223ae27fb416baeff91c6b002b.
The preceding actual shared-rotation K1 and elementary fourth-moment
assertions completed, but later controls were not reached.

That extra assertion was inadvertently taken from the original D0a
freeze 556b32336. The prior D0a correction 0f77aecd7 already proves the
proper mutation contrast: the crossed mutated value is exactly one, and
the collinear-minus-crossed mutation equals alpha1^12*(1-alpha2)^2.
Separate rotations leave a scalar shared-frame correlation despite
deleting the two-rim vector correlation. The true common-rotation
contrast has the different registered coefficient
alpha1^12*(4+(4/3)*alpha2^2).

Correct only the extra assertion, leaving all raw moment formulas and
the main fixture table untouched. Predict byte-identical output SHA-256
and all corrected controls pass on a new bounded replay. Preserve the
first CSV and failure privately. No primary E1 output was accessed.
