"""Add three modules from YM-R134B to a fresh YM-R134S source stage."""
from hashlib import sha256
from pathlib import Path
from sys import argv

source, stage = map(Path, argv[1:])
pins = {
    "EntryBounds": "56fd09afa4034c68d20320458ea36bc5ca46e57d8c023adf30273dc9355d2f9c",
    "TourBounds": "ec9a6f66a2369b52f91959026b028e5ac77b92579711d1cc16c776e2adbef92a",
    "SpatialInsertions": "ba9ac9125eb1a7282dbcb369920a2a2c1a975a7fc86d6a0da557e3227efb954b",
}
for name, expected in pins.items():
    data = (source / (name + ".lean")).read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(name)
    with (stage / (name + ".lean")).open("xb") as out:
        out.write(data)
