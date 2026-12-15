# YM-R485 independent Kimi Fourier reader

Kimi K3.1 supplied the separate C++ reader from the public
R483 formulas and design `49272d13`. The raw response SHA-256 is
`1781f443f5f3d87dd08d248597415a14e84b828eddba90ceb5b6842329e8b3b9`.
The frozen C++ source SHA-256 is
`009681317695e2a6fc37195b16bdc674ba5bc880b2d99a9e934a1ca7988bce85`.
Extraction kept the fenced C++ source. The usage text now
names the common executable `r485`. The output keeps all
computed floating values, including a small zero-momentum
baseline. The response computation is unchanged.

The curl matrix includes signs and coarse-cell offsets before
Cholesky factorization of its Hermitian Gram matrix. Solving
against each coordinate vector constructs the inverse, and
the reader checks the residual against the identity. The
grid has direction zero as its fastest index. A commensurate
shift can reuse the same inverse table with modular index
arithmetic. A soft noncommensurate shift evaluates new
inverses at the shifted momenta.

The lower phase entry uses the negative weight and exchanged
edge offsets. The source tests the conjugate-transpose
identity at opposite external momentum. The phase trace is
the negative squared norm in the two inverse inner products.
The other two traces use the same mesh average. The classical
norm uses a unit complex source per coarse cell and is
reported separately.

On the dimension-two tile, in free-link coordinates `a,b,c`,
the curls are `a`, `-a-b`, `c-1`, and `b+exp(iq)-c`.
The minimizing curls all equal `s=(exp(iq)-1)/4`.
The classical, longitudinal, transverse, and phase responses
are `4|s|^2`, `-3|s|^2/2`, `5|s|^2`, and `-10|s|^2`.
These identities verify the dimension-two checks independently
of any numerical result.

Build using C++17 without fast-math. After the registered
common seal, invoke `r485 d n core|stretch` with the specified
dimension and mesh. Only `SYM` rows go to standard output.
Normalized soft differences go to standard error as `NORM`.
The source audit did not execute any numerical calculation.
