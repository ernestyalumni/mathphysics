# F11 native exact repack pure controls

The separately frozen optimization 2cd8df5c2 compiled successfully in
0.33 s (56,476 KiB peak RSS), with local helper SHA-256
ee40be4b9148672cc1acd43ddf9c191d93395112c8da027ef7624e3042ec4f0c
. The prospective synthetic runner preserved both shared 66,825-entry
normalized hashes, all prior exact affine and combined sign controls,
and all 48 explicit large signed tensor permutation entries and
native minimum. Exit 0, elapsed 3.42 s, peak RSS 61,072 KiB, one
low-priority CPU released. The unchanged reference synthetic runner
at 251f01b6a had elapsed 7.07 s on the same fixtures without these
permutation controls. This is a small pure-algebra timing comparison,
not a new physical chart runtime or sign. The separate full-size
reference replay regression has not been run. The original +++
reference replay 1f841dbef is unchanged.
