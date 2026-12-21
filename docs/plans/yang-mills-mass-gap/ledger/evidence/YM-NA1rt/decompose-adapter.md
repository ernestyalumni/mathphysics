# NA1rt t40 offline decomposition adapter

The t40 run registered at b850e624f0168bd1712afcf78acb34d2cb96a579
finished once, within its time cap. The sealed input is
screen-t40.txt SHA-256
b33d490a602e9b41b10eac154d268987f31f52a32f3688494c6581bfec013b42.

The formula and grouping were already frozen for the t20 pilot
at c6874cb7de9a2d5a4d9fc02178e8c8d1279b09fe and independently
replayed as recorded at 6d06502a8918b3ec7e04607a4ab70aace21af168.
The new adapter is an exact copy of that primary implementation,
changing only its docstring, input seal, N=600, C=32, t=40, and
the registered seed pair 7311001100/7311001101. The producer
parser, per-cube signed formulas, unbiased within-config sample
variance (divisor C-1=31), contiguous 12/25-block grouping,
negative A_raw handling, planning floor, and output schema are
unchanged. In particular the 12- and 25-block group assignments
remain floor(k*i/N) by original configuration ID.

The retrospective screen object preserves the prior formula and
fields for machine comparison. Its allocation choice does not
change the already fixed C32 for any separately approved t80
screen. The primary diagnostic flag remains true iff either broad
se_12 exceeds 1.5 times its se_25.

The independent adapter must be frozen before executing this
decomposition. Agreement uses the same 1e-9 scaled tolerance
on every numeric field and exact metadata, nulls and decisions.
Reconfirm the new H mean and s_25 fields against the old energy
readout of this t40 file (24 values). This is offline analysis
of sealed data only. No new acquisition or t80 launch.
