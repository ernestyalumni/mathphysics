# YM-R477a. Exact Maxwell shell and energy-bin control

Use the magnetic Wick-square weights in R477 at delay one.
The spatial side is 2*pi*R, with R=8,16,32,64 in that order.
The band is [4,8). The shell weight r3(n) is the number of integer
triples, including signs and order, with squared norm n. Emit

    SHELL n count

for every n from 0 through 262144=(8*64)^2, once in ascending order.
Require the first eight counts to be 1,6,12,8,6,24,24,0.
The producer enumerates nonnegative triples with sign
multiplicities on each RTX. The independent shell reader uses
Jacobi's two-square formula and sums over the signed third
coordinate on ARM. The two methods must match exactly.

For each R, emit 4R disjoint half-open energy-bin counts in
ascending k, k=4R,...,8R-1. All positive n and m count ordered
pairs of spatial momentum states with multiplicity r3(n)r3(m).
Classify [k/R,(k+1)/R) by exact comparison of
sqrt(n)+sqrt(m).

    PAIR R k count

In the direct reader the largest allowed m for the strict upper
cut sqrt(n)+sqrt(m)<T is T^2+n-floor(sqrt(4*T^2*n))-1 for n<T^2.
Correct any numerical square-root seed with integer checks.
Compare another reader using the squared predicate, an independent
integer root, or an exact endpoint recurrence. Subtract the two
strict cumulative counts so equality at the lower endpoint is
included. No zero photon mode is counted.

For weighted diagnostics build integer bounds for
f(n)=sqrt(n)/R times exp(-sqrt(n)/R), on scale 2^32.
Enclose sqrt by integer roots. For x in [0,8], use degree
19 and 20 alternating Taylor bounds for exp(-x/8), with directed
arithmetic, then raise to the eighth power. Sum products of
lower or upper endpoints using ordered shell multiplicities.
Divide by the fixed scale squared and multiply by
2/(3*(2*pi*R)^6), with pi enclosed by a certified constant
or Machin's formula. Record exact weighted endpoints and
the normalized diagnostics. A second host can independently
spot-check the bounds in decimal arithmetic, while the
integer shell and pair streams require byte agreement.

Predict at R64 that the fixed-band vacuum mass agrees within
1% of the positive continuum integral from 4 to 8. Predict the
largest upper weight of two neighboring bins divided by the
full band's lower weight is below .03 at R64. Seven intervals
of width at most 1/R then cover less than .21 of the marked band.

Freeze both sources and deployed binary digests before
acquisition. Budget two minutes and 128 MiB per GPU, plus a
15-minute niced CPU window for the independent reader. No
measurements enter the analytic Maxwell density calculation.
