# YM-R240 | Packing seven-link blocks after the parity matching

## Result

On every periodic box \((m,2m,2m,2m)\) with even \(m\ge8\), the binary-cube matching in YM-R190 admits an explicit second set of \(V/8\) residual links, where \(V\) is the number of sites. Each has six distinct first-selected neighbors. These neighborhoods are disjoint and cover \(3V/4\) of the \(V\) first-selected links. Conditional on the unchosen residual links the field splits into \(V/8\) independent seven-link blocks and \(V/4\) independent single spins.

Integrating the blocks and the single spins leaves \(23V/8\) links, or \(23/32\) of the original \(4V\). Any packing of this type must leave at least \(17/24\) of the original links. The difference in the remaining fraction is \(1/96\). The construction attains the largest possible size among all packings whose centers share a direction. A complete assignment of all first-selected links is an open combinatorial question here on compatible boxes. It is impossible when \(3\) does not divide \(m\).

## Labels

**conjectured**. Paper construction for the explicit binary matching of YM-R190 Section 3 and the residual dependence lists of YM-R232 Section 1. It uses no statistical assumption on the field or estimate at a physical coupling.

## Evidence

### 1. Three pairs of neighbors

Use positive oriented lattice links, counting both incident links of an axis separately at each site. Assume all four periods \(n_j\) are even and at least four. In the binary four-cube the original matching consists of two opposite parallel edges for each of the four directions. Their three transverse parity bits are a triple \(p_i\) and its complement. Each elementary square has a unique matched edge. Write \(S\) for all positive links projecting to these matched edges. At each vertex both incident links of exactly one axis are in \(S\). Thus \(|S|=V\), with \(V/4\) links of each orientation.

For a residual positive \(i\)-link \(a\), exactly one transverse coordinate \(c\) takes its parity triple, by a single bit flip, to one of \(p_i,\bar p_i\). The six remaining triples are exactly the three single-flip neighbors of each of these two opposite triples. Call the resulting class of links \((i,c)\). The \(S\)-neighbors of \(a\), through its six adjacent plaquettes, consist of the following pairs.

* Two positive \(i\)-links parallel to \(a\), translated by \(+e_c\) and \(-e_c\).
* Both links on the selected axis incident to the first endpoint of \(a\).
* Both links on the selected axis incident to the second endpoint of \(a\).

The two endpoint axes are different. Otherwise the square they span with \(a\) would contain two matched edges. Neither can be \(i\), and neither can be \(c\) since those faces already have their matched parallel edge. Thus the three pairs have three distinct directions and the missing direction is \(c\). This also shows directly that all six selected neighbors are different. All twelve ordered classes \((i,c)\), \(i\ne c\), partition the \(3V\) residual links.

### 2. Explicit packing

Take \(i=1,\ c=4\) in the order of coordinates in YM-R190. The selected positive \(1\)-links have transverse parity \(000\) or \(111\). The residual class \((1,4)\) consists of the entire positive \(1\)-lines at transverse parity \(001\) or \(110\). Choose the links in this class whose starting point \(x\) obeys
\[
                        x_1\equiv\lfloor x_4/2\rfloor\pmod 2 .
\]
The rule is periodic when \(n_1\) is even and \(4\mid n_4\). It uses one of each pair of consecutive links on each candidate line. Every vertex of every such line belongs to exactly one chosen link. The candidate lines contain \(V/4\) vertices, giving \(V/8\) centers.

An \(S\)-link of direction 1 has just two parallel neighbors in this class, at \(x_4-1\) and \(x_4+1\). Their half-coordinates are adjacent modulo \(n_4/2\), hence of opposite parity even across the seam because \(4\mid n_4\). Exactly one of the two is chosen at the given \(x_1\). In the binary cube the four vertices lying on candidate lines have parities \(0001,1001,0110,1110\). They meet each of the two matched edges in direction 2 and each of the two in direction 3 at precisely one endpoint. Hence each \(S\)-link of either direction has exactly one candidate-line endpoint. Exactly one chosen link meets it there. No \(S\)-link of direction 4 occurs in this packing. The spatial length \(n_4=2m\) meets the divisibility requirement for every even \(m\).

The same construction works for any \((i,c)\) with \(n_c\) divisible by four. The two complementary candidate binary edges each have one endpoint on an \(S\)-edge of each of the two remaining directions. The two \(S\)-edges met in a given direction are distinct by antipodal symmetry. This proves the endpoint assertion for every choice of \(i,c\).

### 3. Counting, divisibility and an independent block integral

Every center consumes six selected links, so any packing has size \(P\le V/6\). Every center of a specified direction \(i\) consumes two selected links parallel to \(i\), giving \(P\le V/8\) if all centers have that direction. In a complete packing each direction \(j\) would have \(V/4\) selected links covered in pairs. Thus \(V/8\) centers would use direction \(j\) and \(V/6-V/8=V/24\) centers would omit it. Necessarily \(24\mid V\). On the physical boxes \(V=8m^4\), this forces \(3\mid m\). There is no assertion of sufficiency.

For any packing, condition on all the unchosen residual links. In the original Wilson density each factor involves the unique first-selected spin of its plaquette. Grouping all six factors at a first-selected spin yields \(\exp(t\,y_e\cdot w_e)\) up to a constant. If \(e\) is assigned to a center \(u\), just one of its six routes contains \(u\), and none contains another center. Thus one seven-link block comprises \(u\) and the six \(y_e\) assigned to it. Unassigned first-selected spins have single-spin factors. The conditional reference Haar measure also factors across these groups. This proves the stated conditional independence before integrating any spin. It permits correlations between the seven members of a block.

For \(P=V/8\) the blocks remove \(7V/8\) links and leave \(25V/8\) before eliminating the remaining \(V/4\) single spins. After both operations \(23V/8\) remain, or \(23/24\) of the initial residual links. In general the number left after both operations is \(3V-P\), giving the claimed lower bound \(17/24\) as a fraction of all links.

Equivalently, integrating the first-selected spins first gives the residual conditional density at a center \(u\in S^3\), relative to Haar, proportional to
\[
        \prod_{e\ \mathrm{assigned\ to}\ u}
        j\!\left(t\sqrt{\,1+|s_e|^2+2\langle b_e,u\rangle\,}\right),
        \qquad j(r)=\int_{S^3} e^{r y_1}\,dy .
\]
Here \(w_e=s_e+O_eu\), with \(s_e\) the sum of the five other route quaternions and \(O_e\) an orthogonal real map. Left or right unit-quaternion multiplication and inversion account for all orientations. In particular \(b_e=O_e^*s_e\) and \(|b_e|=|s_e|\le5\). There are exactly six factors at each center. The normalizing integral generally depends on the remaining residual field.

### 4. Batches and a possible exact-cover test

At fixed \((i,c)\) and \(4\mid n_c\), the reverse parity choice on each candidate line gives a second disjoint packing. Together the two packings cover this whole residual class. When all periods are divisible by four, the twelve classes therefore partition every residual link into 24 batches, each of which is a packing. There is no assertion of independence between batches. Any such partition needs at least 18 batches because the 18 residual links adjacent to any one selected link must have different batch indices. Choosing one packing for each of the four possible missing directions covers each selected link three times, once in each of three separate packings.

If \(n_c/2\) is odd, three batches suffice for class \((i,c)\). Let \(h\) be a proper coloring of the cycle of length \(n_c/2\) by \(0,1,2\), for instance alternate \(0,1\) except for the last vertex, colored 2. Give the link starting at \(x\) the color
\[
       (x_i\bmod 2)+h(\lfloor x_c/2\rfloor\bmod(n_c/2))\pmod3 .
\]
The two candidates at an eligible endpoint differ in \(x_i\)-parity. The two parallel candidates around a selected \(i\)-link differ by one step on the cycle and have the same \(x_i\)-parity. Thus every color class is a packing. If \(m\equiv2\bmod4\) then \(n_1/2=m/2\) is odd and \(n_c/2=m\) is even for each \(c=2,3,4\). The three ordered classes with missing direction 1 use three batches each. The other nine classes use two each, giving at most \(3\cdot3+9\cdot2=27\) batches.

There is also an exact-cover reduction when all periods are divisible by four. Translate the first matching by \(e_1+e_2\). The translation in the three transverse bits of a \(j\)-line is a single flip or the complement of a single flip. It is equivalent for the two admissible triples to flipping its partner \(a(j)\), with \(1\leftrightarrow2\) and \(3\leftrightarrow4\). The translated lines are therefore residual, and partition the sites into lines of their respective directions. On each translated \(j\)-line select the link starting at \(x\) exactly when \(x_j\equiv\lfloor x_{a(j)}/2\rfloor\bmod 2\). This gives a perfect dimer matching on the sites. Every first-selected \(j\)-link meets one of these dimers at each endpoint and has just one additional parallel dimer in the neighboring lines of direction \(j\). These are three distinct dimers. A three-coloring of the dimers giving all three colors to every such triple would give three complete packings, one per color. A complete packing contained in this dimer family requires only the weaker condition of a subset meeting each triple once. Neither existence statement is used for the \(V/8\) construction. Different batches refer to the original residual factorization. Integrating one batch changes the law for the next.

## Not done / not checked

GAP: The maximal packing size with unrestricted center directions is open between the constructed lower bound and the counting upper bound on compatible boxes. These counts and conditional products give no uniform functional inequality for the second-spin kernels or for the remaining marginal on a running Wilson field.

## Resume here

For a full assignment on compatible boxes, test whether the three-dimer incidence system admits an exact transversal. For the existing blocks, the explicit six-factor scalar density above identifies the one-spin conditional estimate and the derivative of its normalization that a second entropy reduction would need.
