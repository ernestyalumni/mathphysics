# Mac launcher resource-only amendment

The first staged Mac launch of compatibility source 28780193c stopped
in the resource launcher before executing the reference source.
The installed Darwin Python interpreter reported an unlimited
RLIMIT_AS, but setting both hard and soft limit to 2 GiB raised
ValueError "current limit exceeds maximum limit". A disposable
soft-only setting with the old hard limit yielded the same error.
The initial failure log is preserved and the machine claim released.
No H-stage directory was created and no scientific source ran.

With PI coordination, replace this unsupported address-space setting
on Darwin by a 2 GiB resident-memory stop and audit, one niced child
process, still 600 seconds maximum per stage. The frozen
mac_rss_limit.py launcher polls the individual source process RSS at
0.2-second intervals and kills its process group on either monitored
limit or monitor failure. It records the Darwin post-exit ru_maxrss
(in bytes) and rejects an otherwise successful process if the actual
peak exceeds 2 GiB, allowing detection of a peak between samples.
The monitored RSS rule is not a virtual-address-space limit. It
preserves the registered material machine resource objective on the
authorized platform once that platform refused RLIMIT_AS. The
scientific Python source and its SHA, formulas, fixture, schemas and
controls are unchanged. Preserve all failures, and claim/release under
fresh Mac samples. The parent authorized this resource-only recovery.
