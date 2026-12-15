# YM-R464a. Twisted curl spectrum control

Verify the discrete Hessian geometry of the R464 weak-coupling
coefficient by exact power traces. Shapes (2,2,2), (2,3,4), (4,4,4),
(4,6,8), (8,8,8). All eight sign masks for the three directional
adjoint holonomies, in low-to-high axis bit order. Work on one
adjoint eigenline. Use the twisted forward difference
d_j f(x)=sigma_j(x)f(x+e_j)-f(x), where sigma_j(x)=-1 only if
the jth bit is set and the positive step crosses its seam.
The operator C maps three edge components to faces ij, i<j,
by C(X)_ij=d_i X_j-d_j X_i. In the direct reader use these
incidences and their exact transpose, with indexed links
and both parallel edges at side two.

For powers m=1..10 compute trace((C* C)^m) modulo 1000000007
and 1000000009. The independent reader reconstructs the traces
without the direct link incidence code. Expected result is
2 times the scalar twisted heat stencil power trace. At
m=0 there are 3V edge coordinates, checked separately. The
m=1 result is 12V on each shape and mask. Predict agreement
on all 400 keys with two residues. Save canonical rows
CURL SHAPE MASK M RESIDUE1 RESIDUE2, with SHAPE L1,L2,L3.
This is an exact control of the Hessian. No nonlinear rotor
spectrum or continuum estimate follows from the identities.

Freeze direct CUDA C++ and independent Mac arithmetic before
running. Register both device build pins, sample resources and
release each claim. One RTX GPU per replay, 15 minutes maximum
and 2 GiB device memory. Independent CPU budget one niced
core, at most five minutes. No production Wilson chains.
