# YM-N28 producer reader

This reader is a dependent implementation of the paper and registration at
647c7b906. It was written from the documented stream schema and source, before
opening archived amplitudes. Only a small synthetic control is run by the
controls option.

## Entry points

Run with Python 3 and NumPy. Set BLAS thread counts to one and use nice 19.
The manifest option accepts a private, independently verified seal manifest
with these fields:

    {
      "point": "point label",
      "L": 12,
      "T": 24,
      "beta": "2.3235",
      "streams": [
        {
          "path": "stream file",
          "seed": 9250000001,
          "sha256": "64 hexadecimal characters from the seal",
          "bins": 123,
          "header": {"meas": "100000"}
        }
      ]
    }

The numerical bin count and requested measurements above are illustrative.
The fields bins and header are optional and are checked when given. The
point must have at least two independent registered production streams.
The operator/source pin requires 2000 thermalization updates, a measurement
every 5 updates, bins of 100, tmax = T/2, and levels 0,4,8,16. P header
multiplicities count only transverse momentum and are multiplied by three in
the inference. The manifest itself should be supplied by the measurement
custodian against the corresponding sealed N25, N26, or N27 run record.
A seal digest is required for every stream. No fixture or validation stream
belongs in the manifest.

The reader emits one JSON object to standard output. Use the controls option
before processing any manifest.

## Implementation decisions

Each stream is read twice. The first pass checks the seal and counts complete
GB markers to determine the registered trailing-bin trim. The second pass
validates every row, including delays unused in the test, and the digest
again. Missing rows, duplicate class or bin records, unknown labels,
nonconsecutive bins, nonfinite values, short sealed bins, and any schema or
digest mismatch terminate the reader. Equally sized complete bins are
pooled; a stream with fewer than eight is marked unresolved. The all-orbit
header validation enumerates signed-permutation orbits independently of
the supplied multiplicities.

Welford accumulators store the means and sample variances of contiguous
group means for every registered group size. The same largest-size trim
applies to every estimator. Each stream reports the number of statistics
whose largest variance occurred at each size; ties go to the larger size.
It also reports the median and minimum of largest-size variance divided by
maximum variance among statistics with nonzero variance. The pooled mean and
maximum of the within- and between-stream variances follow the registration.

The adaptive direction uses a Cholesky whitening of the pooled centered
C(0) matrix. The largest component is oriented positively for repeatable
rounding. Its four L1-normalized components are rounded at scale 10^9 and
then the exact rounded L1 denominator is used for interval forms. If a
solve fails, the reader reports that failure and retains all four unit
vectors. All envelopes use the same directions. Tied winning grid values
are resolved by first candidate (unit vectors ordered 0,1,2,3, then GEVP;
delays in increasing order). An incompatible ratio is recorded with
direction and delay, omitted from the weight sum, and marks that primary
envelope unresolved.

The final inference uses exact Python rational intervals and integer grid
bisection. It reports the grid numerator, coefficient vector, delay,
rational ratio and bounds, and count for each retained class, as well as
the rational sums and strict comparisons. The floating displays are
descriptive. A zero weight has no selected direction. The reported exact
sum of weights and sum of squared weights include multiplicity. The
uncertainty envelopes are descriptive, and any exclusion is conditional
on simultaneous validity of the input intervals and the physical
hypotheses of the theorem. The reader offers no upper seed bound.

The controls use the registered rational signals, exact ratio inversion at
101 points for four delays and five periods, orbit enumeration, and exact
checks of both rational g-star thresholds. They do not use archived data.

