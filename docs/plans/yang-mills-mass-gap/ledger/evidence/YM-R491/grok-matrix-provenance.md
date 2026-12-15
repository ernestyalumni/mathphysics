# YM-R491 independent complex matrix reducer

A Cursor Grok model supplied this reader independently from the
R491 design. The raw response SHA-256 is `eb7ce0987a54adaffd743785d0c86054980c447a1284ca939cefdc60c107225a`.
The frozen C++ source SHA-256 is `af45d464a689d83b8a423708abe92288f33a6e64165733c0a6d7f5d762352042`.

The matrix representation is the native plus-Pauli convention
with diagonal entries w+iz and w-iz and off-diagonal entries
y+ix and -y+ix. The forward derivative is h U X and the backward
derivative is -h X U†. The second derivatives have X²=-I.
The plaquette product rule collects four second derivatives
and the six mixed pairs with factor two. A real-space Cholesky
solve checks the harmonic residual and the registered
classical target in both dimensions.

The source audit kept the lowest-parity forest and checks
the first raw free link index explicitly. The first index
is 3 in dimension two and 5 in dimension four. The final
output normalizes the raw first and second derivatives as
required by the registered comparator. The score is beta
times H' divided by sqrt(Vc). The tangent is beta times
the difference H''/Vc minus A_cl. The response is tangent
minus the squared score. The input checks now require the
canonical registered header, exact payload length, finite
unit norms, and bitwise identity on every fixed link.
The complex matrix and harmonic arithmetic are unchanged.

Compile with C++17 without fast-math. After the common seal,
invoke the executable with one sealed raw file. It prints
1024 SCORE rows with frame IDs starting at zero and sends
diagnostics to standard error. No raw files were read during
the source audit or build.
