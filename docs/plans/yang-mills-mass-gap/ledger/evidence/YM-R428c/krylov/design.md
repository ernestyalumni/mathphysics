# YM-R428c J. Vacuum accuracy at arbitrary coupling and finite flux weights

## Design and decision rules

Use I's archived input.txt, digest
598c563178b1b64cdcbddd1b98eee9ae09a1ae29d5b7f3b0679adea7efc4555d.
Recheck against the two H readers. Keep all 969 inputs and the
three inverse tolerances d=1000, 10^6, 10^9. Use exact positive
rational operations, upward rounding and integer comparisons.
The previous H and I proof pins remain separate. Use one niced
desktop CPU. Preregister, freeze and obtain an independent reader
before comparing. This evaluates the implied resources and bounds,
without claiming a four-dimensional partition contraction.

Use H's Q=10^45 and rational F from the fields h_i/Q on each
retained label i. Let V=(2p)^3, E=3V, C=F(identity), I3=integral
F^3 in probability Haar measure, M(X)=ceil(256 log2 X), X>=1.
Use M(1)=0. Calculate M by integer comparison of X^256 with
powers of two. For all K compute C and I3 even outside the
positivity gate. The scalar F here is the local polynomial.
Use the following bounds in units of 1/256 bit on the inverse
squared overlap with the positive vacuum of the finite transfer.

  B0=E M(C)
  B1=(E-V+1) M(C)
  B2=3 M(C)+(V-1) M(I3)
  B=min(B0,B1,B2)

Use the all-face positivity gate of H. For passing rows use
tau3 and tau4 from I. Otherwise return -1 for every bound below.
Compute the following quantities with ceilings on 10^-24.

- R=2p E tau4, the per-period log vacuum error budget from I.
- A=p E tau4, Btime=p E tau_(3 if p=2 else 4).
- W=A+Btime. This bounds the log trace error on the short box.
- TV=Btime+7 A/4, an absolute bound on the change of the
  probability distribution of electric flux at period p, in
  total variation. Test all subsets of the eight fluxes in
  the Walsh estimate and require its nonempty proper maximum
  to equal 7/4. Suppressing twists or merging sectors is invalid.

For each d independently select the first K with R<=1/(2d),
first with W<=1/d and first with TV<=1/d, or -1 if absent.
For the first selection use theta=1/(4pd) and
  T_i=(B_i+256 ceil(log2(16 p d)))/256
to find the least integer j giving
  4j sqrt(theta) >= (347/500) T_i.
Do this also with B. Compare to ordinary powers using B and
  2j theta >= (347/500) T.
These are sufficient steps for two interval-polynomial tests.
At zero coupling use depth zero for every method. Positive
coupling needs a proof of the Chebyshev test without any lower
gap hypothesis. The logarithm of two is below 347/500 by the
positive exponential series. Explain how the trial Gram problem
uses rational data and why the exact Ritz value can be algebraic.
Use both W and the finite trace to bound the full excited fraction.
Report separate uncertainties from the finite contraction itself.

Emit row p n K M(C) M(I3) B0 B1 B2 B ceil(R) ceil(W) ceil(TV)
and sel p n d Kv Ktr Ktv j0 j1 j2 j jpow in the given order.
Missing vacuum selection gives five -1 depths. Reject dropped
short-axis correction, a wrong overlap exponent, a wrong TV
coefficient, and a smaller depth than the registered inequality.
Check exact agreement of every row and selection between readers.
One uses fusion multiplicities and the other scalar polynomial
moments, or another independent exact method.

1. At p=6, beta=2.3898, d=1000 both vacuum and TV select K<=8.
2. The same point requires j>10000 but j<1000000, and jpow>100j.
3. B2 beats B1 at every positive-coupling selected vacuum row.
4. At p=2, beta=.545, d=10^6, the joint choice fits in 91 states
   per link. At p=6, beta=2.3898, d=10^6 it does not.
5. For p=64, beta=4, d=10^6 the certified Chebyshev depth exceeds
   10^9.
6. On each of the six R22 planning boxes at d=1000 the best
   Chebyshev depth is below 2/3 of the unprojected estimate j0.

The comparison is between sufficient tests. No minimal number of
actual operator applications or lower complexity bound is implied.
No use of the R428c D strand comparison or small-beta convergence
is permitted in this argument. The v trial alone remains neutral.
