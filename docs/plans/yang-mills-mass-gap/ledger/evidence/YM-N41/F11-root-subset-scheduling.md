# F11 explicit root subset scheduling and pure chart assembly

Prospective scheduling-only extension on the separate optimized
branch; no active physical source or output changed. Driver and
scheduler accept --roots 0-3,4-7,etc. (unique indices 0..11, integer
inclusive ranges). Default 0-11 unchanged. Every invocation precreates
all 12 roots as honest U placeholders, but visits only the explicitly
selected roots, keeping the same per-root node/depth, exact signs and
per-invocation resource caps. Manifest adds optional selected_roots
list. Its complete flag means execution of the selected subset
finished, not mathematical coverage of all 12 roots. This permits
bounded independent invocations on a fixed chart without changing
the proof.

After all necessary parts are sealed, use the pure root-part merger
to build a new chart directory for ordinary independent replay.
Pass each part directory and an explicit disjoint root range as
directory=range, with union exactly 0..11; no duplicate root use.
The tool checks identical input and invariant SHA, exact heldout.json
digest and six-field success, chart, budgets, targets, epsilon,
node/depth limits, and checks source-root structural fields and
preorder token/count consistency. Partial original invocation may
contribute already completed PASS/FAIL roots only; completed subset
invocations may contribute explicit bounded UNRESOLVED roots.
Copies exact root records and invariant/heldout files into a separate
new output directory; never edits originals. The merged manifest
uses selected_roots=0..11, complete=true (assembly complete),
and mechanically aggregated chart status. It does not verify
polynomial signs, upper witnesses or infer a proof from its copied
status. The independent direct affine verifier must replay every
merged positive leaf and any failure witness normally, then
aggregate all eight charts.

Example: run separate selected ranges 0-3,4-7,8-11 in fresh bounded
chart directories using existing F11 scheduler options plus
--roots 0-3 (etc.). Then

    python3 -B F11-merge-root-parts.py --part CHART_A=0-3 --part CHART_B=4-7 --part CHART_C=8-11 --output-dir NEW_MERGED_CHART

If an old complete-root subset passed before timeout, select that
nonoverlapping completed subset explicitly and preserve its source.
This is certificate reuse, not selecting new numerical thresholds.
All source parts and interrupted outputs retained. Pure merger
uses one niced CPU 30 s/128 MiB after fresh sample/claim/release.
No new acquisition, no source modifications in any active old
run directory. This is source-only pending PI dispatch and
independent verification of merged certificates.
