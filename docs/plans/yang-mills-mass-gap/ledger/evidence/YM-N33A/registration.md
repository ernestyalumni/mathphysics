# YM-N33A — Registered positive SU(2) pinned-star quadrature pilot

## Question

Compare the exact ordinary positive root-star conditional partition in a good flat exterior and the center-flux exterior of N33. This tests the local tensor integration and conditional-partition behavior directly, including a non-Gaussian relative minimum. The calculation is one star on an open SU(2) unit four-cube at fixed bare Wilson beta, with all surrounding links fixed. It is a floating-point numerical control, while the integral and asymptotic exponents in the proof note are analytic.

## Independent formulas

Integrate independent relative angles alpha,gamma,phi with densities 2 sin^2(angle)/pi on [0,pi]. Define a=2 cos(alpha/2), b=2 cos(gamma/2). For the bad center flux pair the nonnegative relative cost is 4-b^2+(a-b)^2/2+ab(1-cos(phi)). For the good all-positive star it is 8-(a+b)^2/2+ab(1-cos(phi)). The primary CUDA computes this positive three-angle integral. CPU independent reader integrates alpha,gamma with angular factor 2 I_1(beta ab)/(beta ab), using scaled Bessel and adaptive quadrature. No magnetic/temporal splitting. Both partitions are divided by their own pinned maximum density.

## Frozen cells and decisions

Run beta=0,1/16,1,4,16,64,256,1024,4096 for each of the two pin cases. CUDA tensor quadrature uses 24,48,96-point Gauss-Legendre on each interval of every dimension; each interval splits at min(pi,8 times the relevant asymptotic width) if the split lies strictly inside the domain. Width alpha is beta^-1/4 for bad and beta^-1/2 for good, gamma and phi beta^-1/2 in both. Every part of [0,pi] is integrated; no omitted tail. The CPU reader may choose independent adaptive quadrature partition and precision.

Predictions registered before data:
1. beta=0 both A=1. At every beta>0 both strictly between 0 and 1. Jensen gives A_bad>=exp(-4 beta) and A_good>=exp(-6 beta). Numerical values below a Jensen floor, beyond relative numerical tolerance, fail.
2. The leading scaled limits are C_bad=2^-3/4 Gamma(3/4)/pi^2, exponent 15/4, and C_good=2^-9/2 pi^-3/2, exponent 9/2. At beta=256,1024,4096 each scaled value is predicted within 20% of the respective limit. No prediction about monotone approach.
3. At each cell, two highest CUDA orders must agree within relative 2e-7, and highest CUDA with independent CPU within relative 2e-7. Any failed cell remains unresolved. CPU adaptive estimates are diagnostics, not rigorous interval enclosures. At beta=0 require absolute agreement 1e-10. Record actual run devices, errors and hashes. No inference about a physical block spectral gap.

## Resource plan

Small CPU independent reader first after freeze, CUDA compile only on niced desktop CPU. GPU launch only after existing N27S/N24/N29/N31/N32 device claims have released, with fresh ym-mon and STATUS. Use a separate scratch directory. Replay both RTX devices if available within thermal limits and time. No device load solely for waiting. A more rigorous future version should use directed Gauss/Taylor or interval integration; no high-precision strength inferred from this floating pilot.

## Pre-data stretch predictions from the independent same-family asymptotic derivation

The additional predicted asymptotic corrections are -9/(256 beta^2) in the good relative scaled partition, and -21/(128 beta) in the bad one. Test at beta 64 and 256. Report beta^2*(beta^(9/2)A_good/C_good-1) and beta*(beta^(15/4)A_bad/C_bad-1), using the two highest CUDA orders and independent CPU values. Stretch targets are [-0.07,-0.01] and [-0.30,-0.04], respectively. If the inter-reader/order disagreement when scaled exceeds 0.01, report this stretch value unresolved even if the primary relative tolerance passes. No alteration to the primary gates. This is a numerical control of a distinct analytic prediction, not a directed proof of the expansion.
