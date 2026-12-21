# Independent selected full open cap-two block checks

The independent source 7c6e121c4 ran once for each complete primary block ac9e924e6. All runs exited zero under their prospective 300 s and 512 MiB CPU limits. The complete manifest, exact coefficient grids, row order, support counts, label bounds, and three table hashes passed for every block. Independently re-evaluating every open row at the sealed rational ancestor exactly rebuilt the two existing fixed-x coefficient chunks for each block. Every selected direct Cartesian matrix-unit value and complete selected PH map agreed. The ancestor transpose mutation was detected in each of the three nonconstant blocks.

| Block | Ancestor rows | Open H | Open PH | Rebuilt H | Rebuilt PH | Selected records (probes/PH nonzeros) | Wall s | RSS KiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 000 | 1 | 1 | 1 | 1 | 1 | 3/1 | .10 | 18012 |
| 111 | 64 | 1856 | 316 | 508 | 50 | 3/7 | .33 | 18688 |
| 212 | 324 | 49008 | 3312 | 5832 | 180 | 3/18 | 3.66 | 25336 |
| 222 | 729 | 179163 | 14748 | 16191 | 525 | 6/58 | 13.23 | 37728 |

The exact probe receipts are open-cap2-independent-000-probes.csv, -111-, -212-, -222- respectively. Their SHA-256 hashes, in block order, are

- 130c6a3468d98737bbf1eae3a4caf1b9b24bb19fb3a3b371e6518b261074856c
- a38e34b9eddcd9c0315f9ec96a31accdcbe21993c430da370178624790c3f76d
- 8ddcacf18842c94e431c2fa42034a8d8eec31da68a5e1e2bdae3303529649006
- 1e98af9a8cf9ea98bbf1bbd10f2c98f04c8e7ee3405ab3e94a20fc671a325e36

The corresponding primary complete manifest hashes are

- 51bcd3c120afc0f952d32a353fdccc35ac1b21cd5d9b0d6d558fd9bbf7077b23
- d84da8fa70d5f2509aa801fc67415e84d3c05c616f3aea0380d57c846d125a5d
- 54d6c9ad21d82da93abbd00dba7467f273df70681883cdb98797488690b1bd19
- 69291dc97ab18bd36c4836e1e452233c8218cd5ad5e00a44a4c216f7ba258603

All resources were released. Complete fixed-x equality is a linear assembled-block control involving every supplied coefficient. The independent Cartesian and compact PH checks resolve the five prospectively selected matrix-unit rows, not all their unobserved coefficient entries. This is a same-family independent capacity and selected assembly verification, with no full cap-two quadratic moment table, omitted-tail sign, or continuum inference.
