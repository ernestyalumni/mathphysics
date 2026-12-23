# Independent protocol addendum for frozen registration appendix 9134e1de

The exact-controls core source a7b487c6 is unchanged. The primary and independent control files were both sealed before read of the primary mathematical controls; their shared values have already been compared by exact fraction arithmetic. This addendum freezes the mechanical common-key comparison and the newly specified H-column sidecar gate before any such execution or read of any geometry, arithmetic, sampler, or physical raw output.

The adapter `independent_protocol.py` imports the frozen independent reader and verifies input hashes before dispatch. Its independently checked geometry, arithmetic, and synthetic gates use the same registration as the core. In the cell gate it checks the sidecar's complete root/column layout, every per-column cap and failure flag, then independently aggregates sum, maximum, OR and exact represented maxima for every root. Every raw checkpoint must match those aggregates. The timing receipt is parsed for all three unique registered stderr keys at their declared decimal format and bound by its own sealed hash. The common JSON adds the sidecar digest; paired checkpoint diagnostics remain a separate file if requested.

The primary code and any non-control primary data have not been read. No sidecar or adapter code has been executed. Resource limits and separate dispatch conditions from the frozen reader registration continue to apply.

Prospective CLI from the evidence directory, all outputs fresh under workspace2 Data:

    python3 -B independent_protocol.py compare-controls OWN OWN_SHA PRIMARY PRIMARY_SHA NEW_JSON
    python3 -B independent_protocol.py geometry GEOMETRY GEOMETRY_SHA COLUMNS COLUMNS_SHA NEW_JSON
    python3 -B independent_protocol.py arithmetic NORMALIZER NORMALIZER_SHA FIELD FIELD_SHA NEW_JSON
    python3 -B independent_protocol.py synthetic RAW RAW_SHA NEW_JSON
    python3 -B independent_protocol.py cell RAW RAW_SHA NEW_JSON --hcolumns SIDECAR --hcolumns-sha SIDECAR_SHA --diagnostic-output NEW_DIAGNOSTICS
    python3 -B independent_protocol.py cell TIMING_RAW RAW_SHA NEW_JSON --hcolumns SIDECAR --hcolumns-sha SIDECAR_SHA --timing-log TIMING_STDERR --timing-log-sha TIMING_SHA --diagnostic-output NEW_DIAGNOSTICS

The exact shared probability keys are mapped from the independent sealed rational control values, including the algebraic W and bias terms; the observed-sign square is independently enumerated from the sign law. The adapter does not rerun the registered fork enumeration. All new comparisons are CPU-only and require fresh monitoring, claim and release. They do not authorize any physical acquisition.
