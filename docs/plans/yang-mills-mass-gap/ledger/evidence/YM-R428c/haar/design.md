# YM-R428c C5a. Haar moments for electric eigenvectors on the 24-link cube

## Before contraction

Hold C3 and C4 at 436213bd and 7e134679. Reuse only their
geometry and the convention M=sum over 24 fundamental half
traces. This study uses ordinary probability Haar integration
at a single time and no magnetic or electric cutoff. It is a
step toward an ordered eigenvalue estimate, separate from the
earlier powers of the transfer. Use one low-priority desktop
core and independent Python programs from two model families.

In the notation of C2 let B_j be the unscaled trace around the
length-two winding loop on the pair of x bonds at transverse
site j in 0,1,2,3 (two bits y,z). For k=2,4 compute
  E M^k,    E B_0 B_j M^k.
The first corresponds to h=-1 and the four other entries to
h=j. Bit vertices v=0..7 are ordered x,y,z from low to high.
Link id 3v+a starts at v in direction a=0,1,2. List faces
at each v in direction pairs xy,xz,yz in this order. Each
ordered product of k faces contributes. Group as sorted
tuples weighted by their multinomial coefficients. Individual
bond center flips kill all tuples unless the XOR of the face
boundaries equals the XOR of the inserted winding loops.
Keep both parallel positive bonds. Compute each nonzero candidate
using two independent methods even when its integral vanishes.

1. Work with matrix entries in closed oriented words. On each
   link with 2p occurrences use all pairings and one denominator
   (p+1)!. Opposite orientations impose Kronecker deltas at
   the endpoints. Equal orientations impose alternating tensors
   with a consistent order for the two occurrences at both ends.
   Sum the remaining binary index constraints. Divide each face
   trace by two, leaving each B unscaled.
2. Fix a spanning forest in the used graph. In these words
   expand unit quaternions into scalar coordinates. Integrate
   all real coordinate monomials using the sphere moments in
   four dimensions. This gives half traces also for B, so
   multiply the two-loop answer by four. Check the forest
   deletion using ungauged and gauged values of method one.
   Independently rebuild the contributing supports and weights.

Also enumerate every common output label vector in multiplying
B_0 and B_j by one face each. If an edge of the starting loop
is also in the face, allow label zero or two on it. Keep all
other edge labels. Count powers of the temporal coefficients
a_1 and a_2. Use this check to place the matrix elements of
the second moment in the correct electric eigenspaces on paper.

Reject an orientation reversal on one edge, signing or merging
both parallel links as one, dropping the shared-edge zero channel,
or losing the factor four in the independent two-loop integral.
Require exact equality for each surviving diagram, all supports
and multiplicities, the common labels and all ten moment sums.
Publish the four-loop and vacuum moment results, test the
three transverse Fourier modes and retain failed predictions.

## Predictions

- At degree two the vacuum is 6. The loop matrix has diagonal 6,
  nearest transverse entries 1/4 and opposite entry zero.
- For one initial winding loop there are 16 disjoint faces and
  8 faces sharing one link. Adjacent loops give four common
  ordered paths, all with four label-one bonds and no label two.
  Diagonally separated loops have none.
- At degree four the vacuum is 1713/16, counting six closed
  four-face tori. The loop diagonal equals that vacuum moment.
- The loop fourth moment is positive definite. The uniform
  Fourier mode gives the largest value, below 160, and the
  opposite-site entry is positive.

These local Haar moments do not determine a nonzero-field gap.
The eigenvalue and remainder decisions will be registered
separately before testing them.
