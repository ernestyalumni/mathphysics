# L5e acquisition scheduling after the pilot

The paired pilots in 253a8835 match. The laptop uses one
Newton core. Its CPU reached 97–98 C while working, so
keep the FLINT work entirely on the desktop.

Allow up to three independent niced desktop cores for the
remaining FLINT channels subject to a fresh local sample,
each on its own nonoverlapping, previously fixed group.
Use one process each for first (8 and 128), rest (12 and 16)
and last (32 and 64). The pilot and completed files remain
unchanged. Each process uses the one frozen executable and
the previous ordering within its group. No additional CPU on
the laptop, no additional GPU, and no change of dispersion,
code, input, selection, checks or accuracy threshold. Use
one desktop core for ranks when the groups have finished.

This scheduling change follows the temperature readings
and precedes launching rest or last on the desktop. At
the time of this decision no ranks had been evaluated.
