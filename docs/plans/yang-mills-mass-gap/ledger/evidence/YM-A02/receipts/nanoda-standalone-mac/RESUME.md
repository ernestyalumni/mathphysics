# YM-A02 on the Mac: stopped 2026-11-29 18:46 PST (02:46 UTC Nov 30) at Ernest's request (Mac restart)

Nothing here starts by itself. No cron entry, no launch agent, no waiting loop.

What ran: one process, nanoda_bin (second Lean kernel, nanoda_lib 0.4.32 at commit 0da9f98), on
solution.export (3.2 GB, sha256 f1268ab0...4206d43c, the export of YangMills.jointExistence).
Started 01:32 UTC, stopped by kill after 74 minutes without a verdict. It printed nothing.
State when stopped: three of the four worker threads had already exited, one was still running
(58 minutes of CPU, about half of it system time; a 2 s stack sample shows it in a hash-table
rehash, see out-t4/sample.txt). Sampled peak memory 27.4 GB. nanoda has no checkpoint: a new run
starts from the beginning.

The system sample records a 58.7G physical footprint. Sampled RSS and physical footprint are different metrics. The private handoff holds the restart command.
