#!/usr/bin/env python3
"""Pre-data full-array synthetic comparison of native FLINT and F3 root controls."""
import argparse
import importlib.util
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

import product_simplex_bernstein as psb


def load(name, filename):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(filename))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


fast = load("flint_root", "F11-flint-root.py")
driver = load("sign_driver", "F11-cap2-simplex-cover.py")

SPARSE = {
    (0,0,0,0,0,0):F(5,7), (8,0,0,0,0,0):F(-3,5),
    (1,3,5,2,1,5):F(2,11), (4,2,1,4,2,2):F(13,17),
    (0,0,8,0,8,0):F(-2), (2,0,0,1,1,2):F(3),
    (7,0,4,0,0,7):F(-19,23),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dense_fixture():
    powers = [tuple(index[1:] for index in psb.compositions(8,d+1)) for d in (1,2,3)]
    result = {}
    for a,b,c in itertools.product(*powers):
        key = (*a,*b,*c)
        numerator = (sum((i+1)*k for i,k in enumerate(key))%11)-5
        if numerator:
            result[key] = F(numerator,7)
    return result


def compare(name, polynomial, vertices, root, helper):
    before = perf_counter()
    reference = psb.convert(polynomial, vertices, 8)
    elapsed_reference = perf_counter()-before
    before = perf_counter()
    candidate = fast.convert(polynomial, vertices, 8, helper)
    elapsed_fast = perf_counter()-before
    require(candidate.scale == reference.scale and candidate.values == reference.values,
            f"whole-array comparison failed: {name} root {root}")
    report = {"fixture":name,"root":root,"controls":len(reference.values),
              "sha256":psb.normalized_digest(reference),
              "reference_seconds":elapsed_reference,"flint_seconds":elapsed_fast}
    print(json.dumps(report,sort_keys=True),flush=True)
    return report


def witness_test(helper, vertices, output, negative):
    key = (0,)*7
    rational = {m:{} for m in driver.MOMENTS}
    rational["M"][key] = F(1)
    if negative:
        rational["Z"][key] = F(2)
    else:
        # On chart +++, this makes the directed lower numerator exactly one:
        # product_i (1+a_i)^4 = 2^12 / product_i D_i^4.
        base = (1+F(".074"))*(1-driver.EPS)**2-driver.EPS
        rational["Z"][key] = base
        for a,b,c in itertools.product(range(5),repeat=3):
            k = (a,b,c,0,0,0,0)
            coeff = -F(math.comb(4,a)*math.comb(4,b)*math.comb(4,c),4096)
            rational["Z"][k] = rational["Z"].get(k,F(0))+coeff
    scale = math.lcm(driver.EPS.denominator,*(x.denominator for m in rational.values() for x in m.values()))
    coefficients = {m:{k:int(scale*v) for k,v in table.items()} for m,table in rational.items()}
    evaluator = driver.ChartEvaluator(coefficients,scale,"+++")
    numerators = {m:driver.chart_numerator(coefficients[m],"+++",2 if m=="M" else 4)
                  for m in ("M","Z")}
    driver.validate_chart(numerators,evaluator)
    d2,d4 = driver.denominator(2),driver.denominator(4)
    eps_int = int(driver.EPS*scale)
    a = driver.square(driver.combine((1,numerators["M"]),(-eps_int,d2)))
    b,lin_scale = driver.target_b(numerators,scale,d4,eps_int,"u")
    controls = driver.lower_controls(fast.convert(a,vertices,8,helper),
                                      fast.convert(b,vertices,8,helper),
                                      scale,lin_scale,"u",driver.BUDGETS["combined"]["u"])
    driver.check_root(controls,vertices,evaluator,"u",driver.BUDGETS["combined"]["u"],0)
    record = driver.root_record("combined","u","+++",0)
    name = "negative" if negative else "positive"
    driver.cover(record,controls,vertices,evaluator,output/f"{name}.json",4,2)
    require(record["status"] == ("FAIL" if negative else "PASS"), f"synthetic {name} decision")
    if negative:
        expected = (1+F(".074"))*(1+driver.EPS)**2-2+driver.EPS
        require(F(record["witness"]["upper"]) == expected < 0, "synthetic upper witness")
    return name, record["status"]


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--helper",required=True,type=Path)
    parser.add_argument("--output-dir",required=True,type=Path)
    args = parser.parse_args()
    require(args.helper.is_absolute(), "absolute helper path")
    args.output_dir.mkdir(exist_ok=False)
    roots = tuple(psb.root_vertices())
    rows = []
    for root in (0,7):
        rows.append(compare("shared_sparse_m8",SPARSE,roots[root],root,args.helper))
    rows.append(compare("dense_m8",dense_fixture(),roots[0],0,args.helper))
    rows.append(compare("constant_m8",{(0,)*6:F(7,13)},roots[0],0,args.helper))
    # A mixed exact edge check after native root conversion, using the unchanged recursion.
    control = fast.convert(SPARSE,roots[7],8,args.helper)
    children = psb.bisect(control,2,0,3)
    probe = ((F(2,3),F(1,3)),(F(1,7),F(2,7),F(4,7)),
             (F(1,11),F(2,11),F(3,11),F(5,11)))
    for child,current in enumerate(children):
        vertices = psb.move_vertices(roots[7],2,0,3,child)
        require(psb.evaluate_controls(current,probe) ==
                psb.evaluate_power(SPARSE,psb.chart_point(vertices,probe)), "mixed edge evaluation")
    decisions = dict(witness_test(args.helper,roots[0],args.output_dir,x) for x in (False,True))
    with (args.output_dir/"synthetic-report.json").open("x",encoding="ascii") as stream:
        json.dump({"full_arrays":rows,"edge_checks":2,"witness_controls":decisions},
                  stream,indent=2,sort_keys=True)
        stream.write("\n")
    print("PASS complete cap-two arrays, edge continuation, positive and strict upper witness",flush=True)


if __name__ == "__main__":
    main()
