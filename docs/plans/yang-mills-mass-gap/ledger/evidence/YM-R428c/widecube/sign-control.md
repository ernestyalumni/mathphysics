# L2a sign control, after a failed prediction

The initial check at `ca2a0517` terminated at its first
`mixed exits` assertion. All three binary outputs and
logs had already matched, with 798,849 states, 26,850,708
moves and 8,011,152 negative moves. The verifier had
streamed the entire graph and extracted the old dimensions.
It had not reported any of the crossing counts. Preserve
the initial verifier, graph and partial log.

We predicted both signs at each exit because the full
graph is signed. That reasoning missed the bipartite
incidence of the four corners of *one square*. In the
K5c1 convention the only negative local case is A raised
and B lowered. Put a and b equal to the numbers of
raised parallel edges along the two in-face axes, in
cyclic order. Each A edge meets each B edge exactly once.
The sign of any nonzero move is thus
\((-1)^{a(2-b)}=(-1)^{ab}\). It can be negative
only for \(a=b=1\), and in this case it is always
negative. In particular a negative move never changes
total degree. The two adjacent raised links are also
the unique negative class in the independent variable
order, which may exchange the two axes.

Before examining the missing crossing counts, register
the replacement diagnostic. Check this sign on **every**
move from all three agreed outputs. Report counts for
all nine ordered \((a,b)\) classes, requiring every class
present. Retain all old tests except the erroneous
mixed-sign requirement, replaced by strict positivity of
all moves that cross a cutoff and the full nine-class
test. Rebuild the legacy binary under another name and
compare both extractions to each other and to K5c1.
No data generation is to be repeated or edited. Make
the distinction between the failed prediction and
these new checks explicit in the report.
