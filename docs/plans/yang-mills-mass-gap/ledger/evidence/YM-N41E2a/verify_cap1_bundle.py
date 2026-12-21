"""Independent exact sparse-axis CPU contraction of the physical cap-one bundle."""
import csv
import hashlib
import itertools
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

ZERO = (F(0), F(0))
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
SHAPES = {"Wy": (5, 5), "G": (55, 55), "W0": (15, 15),
          "my": (5, 1), "mg": (55, 1)}
TENSOR_SHAPES = {"H": (5, 5, 5, 55), "PH": (15, 55)}


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def magnitude(a):
    return abs(a[0])+abs(a[1])


def rational(row, key):
    numerator = int(row[key+"_num"])
    denominator = int(row[key+"_den"])
    value = F(numerator, denominator)
    assert value.numerator == numerator and value.denominator == denominator
    return value


def unravel(index, shape):
    coords = []
    for width in reversed(shape):
        index, coord = divmod(index,width)
        coords.append(coord)
    assert index == 0
    return tuple(reversed(coords))


def load_table(path, name, manifest):
    filename = name+".csv"
    file = path/filename
    assert hashlib.sha256(file.read_bytes()).hexdigest() == manifest["sha256"][filename]
    data = {}
    flat = name in TENSOR_SHAPES
    previous = None
    with file.open() as stream:
        reader = csv.DictReader(stream)
        expected = (["flat"] if flat else ["row", "col"]) + ["re_num","re_den","im_num","im_den"]
        assert reader.fieldnames == expected
        for row in reader:
            if flat:
                linear = int(row["flat"])
                assert linear >= 0
                key = unravel(linear, TENSOR_SHAPES[name])
            else:
                key = int(row["row"]),int(row["col"])
                assert all(0<=i<d for i,d in zip(key,SHAPES[name]))
            assert previous is None or previous < key
            previous = key
            value = rational(row,"re"),rational(row,"im")
            assert value != ZERO
            if not flat:
                assert value[1] == 0
            data[key] = value
    assert len(data) == manifest["nonzero_rows"][filename]
    if name in ("Wy","G","W0"):
        assert all(data.get((j,i),ZERO) == val for (i,j),val in data.items())
    return data


def accumulate(out, key, value):
    result = add(out.get(key,ZERO),value)
    if result == ZERO:
        out.pop(key,None)
    else:
        out[key] = result


def axis_map(data, axis, matrix):
    columns = {}
    for (target, source),value in matrix.items():
        columns.setdefault(source,[]).append((target,value))
    out = {}
    for index, value in data.items():
        for target, weight in columns.get(index[axis],()):
            key = index[:axis]+(target,)+index[axis+1:]
            accumulate(out,key,mul(weight,value))
    return out


def mean_axis(data, axis, mean):
    out = {}
    for index,value in data.items():
        weight = mean.get((index[axis],0),ZERO)
        key = index[:axis]+index[axis+1:]
        accumulate(out,key,mul(weight,value))
    return out


def bilinear(data, transformed):
    total = ZERO
    for index,value in data.items():
        total = add(total,mul(value,transformed.get(index,ZERO)))
    return total


def mapped(data, matrices):
    out = data
    for axis,matrix in enumerate(matrices):
        out = axis_map(out,axis,matrix)
    return out


def check_manifest(manifest, coefficients):
    assert manifest["basis"] == "N41-E0-averaged-sym-forward"
    assert manifest["pairing"] == "bilinear"
    for key,value in {"cap":1,"shared_cap":4,"y":5,"g":55,"projected":15,
                      "fixture":"rational","subset":"12-13-23","regime":"physical-grid20"}.items():
        assert manifest[key] == value
    expected = ((1,2,2,4),(2,1,-4,2),(2,-4,2,1))
    assert [[F(x) for x in vals] for vals in manifest["input_key"]] == [[F(x,5) for x in vals] for vals in expected]
    labels = []
    for ns in itertools.product(range(2),repeat=3):
        for r in itertools.product(*(range(0,2*n+1,2) for n in ns)):
            if abs(r[0]-r[1])<=r[2]<=r[0]+r[1]:
                labels.append([*ns,*r])
    assert sorted(labels) == manifest["projected_labels"]
    assert len(labels) == 15
    with coefficients.open() as stream:
        expected_grid = [F(int(row["rounded_num"]),int(row["rounded_den"])) for row in csv.DictReader(stream)]
    assert len(expected_grid) == 9
    assert [F(x) for x in manifest["coefficients"]] == expected_grid


def main(bundle_path, coefficients_path, oracle_path):
    manifest = json.loads((bundle_path/"manifest.json").read_text())
    check_manifest(manifest,coefficients_path)
    names = (*TENSOR_SHAPES,*SHAPES)
    assert set(manifest["sha256"]) == {name+".csv" for name in names}
    data = {name: load_table(bundle_path,name,manifest) for name in names}
    H,PH = data["H"],data["PH"]
    W,G,W0 = data["Wy"],data["G"],data["W0"]
    my,mg = data["my"],data["mg"]
    gy = H
    for axis in (2,1,0):
        gy = mean_axis(gy,axis,my)
    hy = mean_axis(H,3,mg)
    ph = mean_axis(PH,1,mg)
    results = {
        "M": mean_axis(gy,0,mg).get((),ZERO),
        "Z": bilinear(gy,axis_map(gy,0,G)),
        "U": bilinear(hy,mapped(hy,(W,W,W))),
        "V": bilinear(H,mapped(H,(W,W,W,G))),
        "U0": bilinear(ph,axis_map(ph,0,W0)),
        "V0": bilinear(PH,mapped(PH,(W0,G))),
    }
    with oracle_path.open() as stream:
        oracle = {row["moment"]: F(int(row["numerator"]),int(row["denominator"]))
                  for row in csv.DictReader(stream)
                  if (row["K"],row["regime"],row["subset"],row["fixture"])
                  == ("1","physical","12-13-23","rational")}
    assert set(oracle) == set(MOMENTS)
    for moment in MOMENTS:
        real,imag = results[moment]
        assert imag == 0 and real == oracle[moment], (moment, real, imag, oracle[moment])
    print(json.dumps({"moments":{key:str(value[0]) for key,value in results.items()},
                      "sizes":{name:len(table) for name,table in data.items()},
                      "manifest_sha256":hashlib.sha256((bundle_path/"manifest.json").read_bytes()).hexdigest()},
                     indent=2,sort_keys=True))


if __name__ == "__main__":
    main(*(Path(p) for p in sys.argv[1:]))
