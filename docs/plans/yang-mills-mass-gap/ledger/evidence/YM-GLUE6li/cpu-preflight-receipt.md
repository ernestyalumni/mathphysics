# GLUE6li paired-pilot CPU preflight receipt

Producer freeze 2cfb93c0c, source and upstream dependency
hashes verified. The CPU-only geometry and compile completed
exit0 after a fresh local claim. Geometry wall0.09s,
peak RSS12928 KiB. CUDA compile wall34.29s, peak RSS335104 KiB.
No source repair and no GPU acquisition. CPU released.

The geometry files and metadata are sealed:

    geometry.txt   54edf67a86cb352690651a26c0efe62120ba883db6ec10b8f5e28123d5827fbb
    geometry.json  bae9c8e622bb411aae08d532ab8a062470a0175021f4b6bb182b12bce840f97d
    pin_keys.csv   1c7fc1fdfc3bb194ca9da6ef5714c8ae86b46f2b0e901a25f73ef04f1f938f96
    inventory      3d0819dbda30e89a6beaef43bdb04a74f80551dfc1b89dc3c7637b4f70f2d13c

The compact state is 426 links (80 free, 314 common
pins, 32 shell pins). Every one of the eight update
classes has ten events; all 248 active plaquettes are
included. The D and V compact IDs are 209 and 413.
The full pin inventory is 5056 z and 48 shell rows.

Producer source SHA
1da94dae661a1ed0c0231b8108c925a1529e1acfd6051eef89aded0a1fc7404e.
Geometry source
b0416b3f726b38188987869a03e042c19c291cbef784a95d5cfa6abd2eac7a6f.
Wrapper
d8cc70fd13cbdac4fa0f629973d72be0173073a698bfacda7b7921d6b6d56311.
Frozen primary Stage B reducer
394bf2b9a6007432c0394ba6b0f4c964a90ceaf8a5c5f42e918d6797e2eb3275.
Source inventory
eb508a15f817eb1fa382757aa1b631843a151694e1e343bd1f52d6a3a247ab9a.

Successful executable SHA

    5201c71d5e3185995a7c17d757d7d096d9cbcae4d8c897ed1a9dee632a753807

This does not authorize a stationary-target pilot. The
independent Stage A geometry/control gate at 60ec4023
must complete before the three synthetic/timing
invocations. The previously registered Stage B timing,
independent-reader freeze and fresh dispatch remain
mandatory. No raw field or physical result in this receipt.
