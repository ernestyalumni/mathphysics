# YM-R428c C1. Noncollapsed spatial torus, integer inventory

## Inputs, design and gates, before running

Use the spatial graph of a four-dimensional periodic SU(2) Wilson system.
It has eight vertices, with vertex index x+2y+4z and x,y,z in {0,1}.
Link 3v+a leaves v and ends at v XOR (1<<a), for a=0,1,2. In each
direction the two positive links joining the same sites are distinct.
A seam uses the four links of that direction whose source coordinate
in the direction is one. Use a three-bit flux in x,y,z order, x the
least significant. Keep all sectors. The link spin labels in this
inventory are 0 and 1/2.

Compute the complete 8 by 25 histogram h by enumerating the 2^24
supports on a GPU. For vertex degrees 0 through 6 the singlet
multiplicities are 1,0,1,0,2,0,5. Multiply over all eight sites.
Bin by the XOR of seam crossings and by the support size. Also count
admissible supports before multiplicity. Require agreement of opposite
seams on each admissible support. The electric trace contribution in
flux f at period p is sum_k h[f,k] r^(pk), r=I_2(t)/I_1(t). Every
entry fits an unsigned 64-bit word by the bound 2^24 times 5^8.

Form the 24 separate plaquette masks at each site v and pair of axes
a<b in lexicographic order. The four positive links are (v,a),
(v XOR 2^a,b), (v XOR 2^b,a), (v,b), irrespective of orientation
when reduced modulo two. Count sets of plaquettes by size and XOR
boundary. For the magnetic bounds keep the full size histogram for
each boundary. Use a 14-bit coordinate system on their row space
if convenient. Record its rank. Disallow collapsing a wrapping face
with another face. The format of each file is plain decimal text with
no header, one row per mask in ascending numerical order. Column 1 is
the flux (for the electric file) or physical 24-bit boundary (for the
face file). Columns 2 through 26 give the counts for sizes 0 to 24.
The unweighted electric support counts use the electric format.

The independent model-family CPU reader should generate the cycles by a
spanning tree or another inequivalent construction, and use elimination
or polynomial accumulation for the magnetic counts. It must compare all
entries without reading the device source. Compare both GPUs if free.
Report checks for a single selected link, the empty graph, two-link
windings, one elementary square, seams, omitted links, and a changed
face. Reject omission of one winding bond, flipping both parallel
bonds in a seam, and mutation of one degree-four multiplicity or one
boundary. All comparisons are integer equality, withhold on any failure.

## Predictions

There are 2^17 even supports, with 2^14 in each flux. Every odd size
vanishes. Size zero is the unit in sector zero. Size two contributes
four per single flux. Size four gives 42,16,32,0 per sector of respective
flux Hamming weight 0,1,2,3. The neutral count includes 18 disjoint
parallel-axis winding pairs and 24 elementary squares. Size 24 gives
5^8 neutral states. Size 22 gives 4 times 4 times 5^6 states per single
flux. Opposite seams agree. The magnetic boundary rank is 14 and each
boundary has 1024 preimages, all center neutral. The closed-face
polynomial has constant one, no odd sizes and six size-four planes.

The electric cutoff omits higher representations. No interacting
purity claim rests on a finite histogram alone. Register an independent
infinite-tail argument before testing an interacting prediction.
