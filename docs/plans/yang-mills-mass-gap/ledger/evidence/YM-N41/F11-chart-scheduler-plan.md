# F11 bounded combined chart scheduling

Source-only orchestration. This adds no mathematical definition,
physical input, ratio threshold, certificate acceptance criterion,
root depth or per-root node cap. It simply invokes the frozen F11
driver with the combined allocation and targets u,ell,S on separate
chart directories. No execution before the PI dispatches the sealed
physical Fourier reconstruction. Native helper must match its pure
synthetic verified binary hash.

Run at most two local niced CPU chart processes at once with stagger
of at least five seconds (defaults two workers/eight seconds). Each
chart receives the previously registered 300 s wall and 512 MiB
virtual memory caps; no GPU. Each invocation obtains an actual fresh
ym-mon sample, then appends a resource claim and launches its own
process. Advisory CHECK is recorded, not interpreted as an automatic
rejection. Failure to obtain a sample prevents that chart launch
and is recorded. Require the provided external storage mount and
existing status log before output creation. A completed or failed
process is reaped and its exact exit recorded before releasing
its resource claim. An interrupted scheduler waits/reaps its own
already bounded children, preserving claims while they run.
No retries or cap increases.

Select all eight charts or a disjoint comma-separated subset
to coordinate simultaneous workers with the PI. Only this scheduler's
two processes count against its local configured concurrency;
the PI coordinates other schedulers and concurrent researchers
by the existing resource log. Each fresh chart process has a
separate output directory run-<chart>/cover for the certificate,
alongside logs, resource receipt and monitor snapshot. A chart's
manifest/hash and actual process-exit status are checkpointed
in schedule-progress.json after completion. The separate independent
verifier can follow each sealed chart directory once completed, and
aggregate disjoint charts. No chart reruns are inferred from
UNRESOLVED or timeout. State distinguishes process exit from
mathematical PASS/FAIL/UNRESOLVED.

All machine-specific paths are command arguments supplied locally,
not repository literals. Example:

    python3 -B F11-chart-scheduler.py --python ABS_PYTHON --driver ABS_F11_DRIVER --fourier SEALED_ABS_FOURIER --fourier-sha256 SHA --conversion SEALED_ABS_CONVERSION --flint-helper ABS_HELPER --flint-helper-sha256 HELPER_SHA --monitor ABS_MONITOR --status-file ABS_STATUS_FILE --mountpoint ABS_STORAGE_MOUNT --output-root NEW_PRIVATE_DIRECTORY --session SESSION --charts '+++,++-,+-+,+--,-++,-+-,--+,---' --workers 2

Use the actual PI-selected disjoint chart set in place of the
example. All driver thresholds and the 64-node / depth-10 root
limits are unchanged. No proof claim derives from scheduling.
