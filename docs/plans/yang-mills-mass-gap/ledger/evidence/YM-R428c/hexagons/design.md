# C7d-1. Exact face and hexagon insertions on an open SU(2) cube

## Objective

Check the local inputs to a higher-order calculation of the periodic
Wilson transfer matrix near small temporal and spatial couplings.
This arithmetic uses the open spatial graph from K5c1 at `8745f2a9`.
It does not prove that the list of contributing periodic diagrams is
complete. That question and the infinite-volume error require a
separate argument.

Use the fundamental real trace \(\chi\), \(S=\sum_{f=0}^5\chi_f\),
and consistent numbering \(f=2i+\epsilon\) for the faces normal to
axis i. Let \(D=420^4\). Row labels a are

1. the constant, numbered 0,
2. the six single-face characters, numbered 1 through 6,
3. the characters of boundaries of all 12 pairs of adjacent faces,
4. the characters of the four cuts of three faces meeting at a
   vertex, each identified with its complement.

Use lexicographic order on sorted face sets in the last two lists,
always choosing the lexicographically first member of a complementary
pair. Those rows are numbered 7 through 22. The last sixteen
characters are the simple fundamental hexagons in the graph.
For each row a, column \(0\le b\le6\), power \(0\le n\le10\),
compute the **integer**
\[
               D^n\int\chi_a S^n \chi_b .
\]
Use that order of indices in the final rows, one space between
fields. This gives 1,771 integers. The spinor sign of a simple
loop in the graph basis is fixed up to a row sign. Keep the graph
sign in raw files. Calibrate each hexagon row by requiring the
first nonzero value in column zero to be positive. Require that
this occurs at power two for pair rows, three for corner rows.
Require the positive physical values in the final convention to
agree with the independent surface calculation on **every** entry
including zeros. Do not choose signs independently by column
or power. Demand exact agreement on the two GPUs as well.

## Two contractions

Use simultaneous powers of the graph of K5c1, one column per
initial condition. No new graph is fitted. Each action changes
degree by at most four. At intermediate step l every contributing
label has degree at most
\(\min(4+4l,6+4(n-l))\le25\). The degree is even, so
the cutoff 24 covers every term. This would not justify any two
hexagon endpoints at power ten. All external loops here have
metric one. The integer absolute value is at most
\((12D)^n\) by the operator norm bound. Use the first fourteen
primes starting at 1,000,000,007 as in K5c6a. Verify product
greater than \(2(12D)^{10}\), signed centered reconstruction,
fixed graph digest, exact divisibility of edge denominators into D
and equality of both GPU tables. Modular entries use ordering
prime, n, b, a. Log the count and positions of phase flips.

Independently reduce the surface cut on a CPU with exact fusion.
For arbitrary scalar face fields \(a_f\), let
\(c_j(a)=\int_{SU(2)}\chi_j(U)e^{a\chi_1(U)}dU\) where j
is twice-spin. With no loop the unnormalized partition function
is \(\sum_j (j+1)^{-4}\prod_f c_j(a_f)\). For a boundary
of disk A of size m, use
\[
    \sum_{|j-k|=1}
     (j+1)^{1-m}(k+1)^{m-5}
            \prod_{f\in A} c_j(a_f)
            \prod_{f\notin A}c_k(a_f).
\]
This covers a one-face insertion as well. Differentiate in
the field at b for a nonconstant column, set all fields to
a and take \(n!D^n[a^n]\). The independent code receives
only an abstract summation task and no graph values. Its
derivation and the precise truncation will be documented.
The two paths use the same label definitions.

## Controls for the small-field expansion

Use the common-field normalized probability proportional to
\(e^{aS}\), computing exact rational Taylor coefficients by
dividing the measured moments by their factorials, D powers
and the partition function. Write V for the centered covariance
of the six faces and H for the centered hexagon by face
cross-covariance. Define C to be the matrix of off-diagonal
ones, G the adjacency matrix of the six faces sharing a link.
R marks each of 12 face pairs on its two entries and \(R'\)
marks its other four faces. The all-ones matrix J below is
four by six. Predictions for this geometry are
\[
 \begin{split}
 V&=(1-a^2/2+5a^4/24-(7/90+1/16)a^6)I
                      +(a^4-5a^6/3)C/16+O(a^8),\\
 H_{\rm pair}&=(a/2-a^3/3)R+(a^3/8)R'+O(a^5),\\
 H_{\rm corner}&=a^2J/4+O(a^4),\\
 H^*H&=a^2(4I+G)/4
         +a^4[-13I/12-11G/24+3C/4]+O(a^6).
 \end{split}
\]
Test every entry through the orders shown including parity zeros.
Check the partition derivative at degree six is 2775. Dropping
the complementary disk from the pair rows must alter 48 cubic
entries. Dropping the corner rows must change the quartic product
by the matrix of all entries \(1/4\). Report the first sheet
affected if a control fails. Keep any discrepancy for diagnosis
and preregister any new procedure.

Use separate claims on the two RTX devices and one niced CPU
on each needed host after current resource checks. Freeze
implementations and decisions before measurements. This checks
finite tensor integrals, without numerical estimates of a
continuum mass gap.
