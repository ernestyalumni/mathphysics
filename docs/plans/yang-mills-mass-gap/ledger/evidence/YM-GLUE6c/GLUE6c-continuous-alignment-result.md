# GLUE6c synthetic terminal alignment controls

The exact directed alignment source and registration c9d370eb4
were frozen before the synthetic test. A fresh Mac mini monitor
sample showed 14 logical CPU threads, 94% system-wide memory free,
275 GiB root free, no thermal or performance warnings. One niced
CPU was claimed for the frozen synthetic-only source. The remote
wall watchdog was 60 seconds, with a CPU limit of 60 seconds and
registered peak RSS cap 128 MiB. Source SHA-256 was checked before
execution and again after returning the archived evidence.

The registered synthetic run exited zero, in 0.13 seconds wall
and 18,792,448 bytes maximum RSS. No GPU or physical heat-bath
sample was used. The resource claim was released.

All five controls passed:

| Control | Result |
|---|---|
| Gauge-equivalent star | 8 raw differing links, raw chord sum about 3.976, exact chosen-gauge cost 0 |
| Single center link defect | Exact chosen-gauge cost 1, exact plaquette lower 1 |
| Omitted-collar mutation | Changed-link-only cost 0, complete edge cost 7 |
| Identical terminal pair | Exact chosen-gauge cost 0 |
| Directed square-root enclosure | Both exact rational inequalities and width control passed |

The star's endpoint support contained 9 sites and 60 incident
links; the first sweep made one strictly accepted exact rational
gauge move and the second made none. The expanded site support had
33 sites and 180 incident links, and made no further moves. The
retained gauge contained exactly one nonidentity site. For the
non-equivalent defect, the two support phases paid 15 and 93
incident links respectively, with no accepted move. The initial
displacement was exactly one in all three full synthetic histories;
the stated chosen costs are also their normalized ratios.

Frozen source seal:

    c41a6586695ecf0783389a240c260e2f337f21955b868fdc59d70d74613f44d3

Sealed synthetic result JSON:

    40c0b91305312ebc33c27361416786e1dad17df14262898b3e25f8c3174041e2

The recorded exact gauges and directed arithmetic give an upper
on the quotient chord metric for each normalized serialized pair.
The synthetic defect also supplies a separate exact lower via
the center holonomy. This is a verification of the terminal
alignment diagnostic. It has not yet been applied to the
GLUE6r repeated heat-bath output. Any physical-history replay
requires its preselected snapshot keys and sealed data schema.
No uniform Wilson transport estimate or lattice transfer gap
is asserted.
