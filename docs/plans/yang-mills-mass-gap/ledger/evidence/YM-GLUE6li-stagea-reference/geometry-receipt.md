# Independent Stage A control and geometry receipt

Frozen independent source 60ec402320ef92e056ed40aef34bc3ba7cca1939, SHA256 f7f44fae4b13220f9dbc02a2564e14de9b68330c114ace9e961f1a0e28ba4942. Producer freeze 2cfb93c0c. After both source freezes and PI dispatch, the independent reader ran its controls and geometry comparison only.

Both exited zero. Manufactured controls passed the 16 ordered native/Hamilton basis comparisons, noncommuting frame fixture, signed-coordinate Haar moment fixture at both starts and checkpoints, and ten malformed inputs. Time 0.35 s, peak 36280 KiB.

The geometry reader matched every compact link record, all eight stage headers and 80 target rows including 480 oriented three-link staple paths (1440 partner IDs), every plaquette key and oriented edge ID, all 5104 complete pin keys, and all metadata. The independently enumerated geometry has 426 compact links (80 free, 314 common, 32 shell), complete common 5056 and shell 48, and 248 active plaquettes (192 source, 60 hidden, four shared). Each of eight direction-parity classes has ten updates. D=209 and V=413. Time 0.28 s, peak 20088 KiB.

Sealed producer geometry input hashes:

- geometry.txt 54edf67a86cb352690651a26c0efe62120ba883db6ec10b8f5e28123d5827fbb
- geometry.json bae9c8e622bb411aae08d532ab8a062470a0175021f4b6bb182b12bce840f97d
- pin_keys.csv 1c7fc1fdfc3bb194ca9da6ef5714c8ae86b46f2b0e901a25f73ef04f1f938f96

Independent controls JSON SHA256 87ad1913458702a73b7b0dfadeabf1353caa65fac5646f088075e9d7d8f3a15b. Geometry comparison JSON SHA256 310364dc77a27b29702226fa92275bf00706690dcc8687b09afde8552b897e53. Private six-file manifest SHA256 287c0ae9205f4f713e29a0cfb8c5a4f6ad25ec1d5165b1f8007a5a6d356d9916, all entries checked.

Gate **PASS** for geometry and manufactured reader controls. One CPU, recorded claim and release, source unchanged. No GPU, synthetic producer output, stationary-field data or physical Stage B accessed. The actual Stage A producer control and timing receipts still require separate validation.
