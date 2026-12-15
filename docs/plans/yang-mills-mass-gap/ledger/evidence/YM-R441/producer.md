# Running the R441 epsilon-wiring reader

The producer in moments.cpp uses the positive-orientation epsilon tensor, inverse magnetic word wiring, and adjugate Haar projectors on at most six tensor indices. It first contracts the fixed paths to matchings. Its innermost sums evaluate the alternating cycles obtained by adding one Haar pairing choice at each link. Negative face exponents change only the connection to the transposed fundamental occurrence. An odd Haar degree is discarded by the link-sign selection rule.

Run from this directory with BUILD set to an existing external build directory. The source uses C++17 with the native signed 128-bit integer type provided by GCC and Clang. It has no nonstandard library dependencies. Freeze the independent reader and satisfy the pilot and full evaluation gates in design.md before generating results.

```sh
c++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -o "$BUILD/r441-moments" moments.cpp
"$BUILD/r441-moments" pilot > "$BUILD/r441-primary-pilot.txt"
"$BUILD/r441-moments" full > "$BUILD/r441-primary-full.txt"
"$BUILD/r441-moments" pilot --mutant omit-z-link > "$BUILD/r441-primary-omit-z.txt"
"$BUILD/r441-moments" pilot --mutant both-z-seam > "$BUILD/r441-primary-both-seam.txt"
```

The pilot has 20 rows. The full evaluation has 4,379 rows. The mutants emit the same pilot row format with their modified ranks and moments, so comparisons can identify the wrong geometry or seam. All fractions are reduced and the only output on standard output is the schema specified in the registration.

The determinant bounds for the degree-two, degree-four, and degree-six Haar Gram matrices are 2, 32, and \(2^{21}\), respectively, by Hadamard's inequality. Cofactors are bounded by 1, 4, and \(2^{16}\). A term can contain at most two degree-six links and at most four degree-four links. If \(n_6\) links have degree six and \(n_4\) have degree four, then \(2n_6+n_4\le4\). Thus a product of Haar cofactor weights has magnitude at most \(2^{32}\). At most 32 cycles contribute factors of magnitude two, and at most 625 diagrams contribute to a term. The common denominator across the ordered words divides the product of the three Gram determinants to powers 6, 4, and 2 respectively. This is at most \(2^{68}\). Before adding a term, its exact quotient is checked against the Cauchy–Schwarz bound for the external basis vectors times the sup norms of the inserted unscaled traces. With at most 36 ordered terms these checks bound the accumulated numerator by \(144\cdot2^{68}\). The division by \(2^k\) adds at most two denominator bits.
