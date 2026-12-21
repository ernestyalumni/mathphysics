# Proposed independent review interface -- side nine (unrun)

Use the independent arithmetic design of YM-R552optc with the following changes:
- A single case R=10 (r=9), d0=147/200, B=107/200, A=22/25.
- B_0=B and B_s=(A-c^s)/d0^s for s>0. Check every sign mass and all 16 sign moments, even if some B_s are negative.
- For all nonzero adjacent orbits require A-C_d-b_d=0. For every finite far orbit with absolute coordinates <=r-1 require A-C_d-b_d>=0. Outside that range use C_d=0 and B<A.
- Compute the threshold (B+1-A)/kappa and require it to be below 97/100.
- Report minimum mass, minimum finite far slack and its orbit, exact threshold, and any mismatch. Independently review the factor 1/A in the weak-defect coefficient.

Paper predictions: all checks pass. This interface is frozen before any computation; an independent family's source must be frozen and the run coordinated if numeric confirmation is requested. No actual-law g is assumed.
