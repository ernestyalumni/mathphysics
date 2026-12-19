#!/usr/bin/env python3
"""Generate only the preregistered N29A synthetic interface fixtures."""
import argparse
from dataclasses import dataclass
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import subprocess

PRIMES = (1000000007, 1000000009)
MODES = (("MOD", PRIMES[0]), ("MOD", PRIMES[1]), ("REAL", 0))


@dataclass
class Fixture:
    name: str
    x_dims: tuple
    yz_dims: tuple
    weight: object
    vertex: object
    expected: Fraction

    @property
    def nx(self):
        return len(self.x_dims)

    def left_dims(self, plane):
        return (1,)*4 if plane == 0 else self.x_dims[plane-1]

    def right_dims(self, plane):
        return (1,)*4 if plane == self.nx else self.x_dims[plane]

    def vertex_dims(self, plane, i):
        ring = self.yz_dims[plane]
        return self.left_dims(plane)[i], self.right_dims(plane)[i], ring[(i-1)%4], ring[i]


def product_indices(dims):
    return itertools.product(*(range(n) for n in dims))


def weight0(x, i, s):
    return (2, 3, 5, 7)[i]


def vertex0(x, i, l, r, prev, next_state):
    return 4*x+i+1


def weight1(x, i, s):
    return 1+(x+i+1)*s


def incoming(x, i, l):
    return 1+(x+i+1)*l


def outgoing(x, i, r):
    return 1+(2*x+i+1)*r


def preceding(i, prev):
    return 1+(i+1)*prev


def following(x, next_state):
    return 1+(x+2)*next_state


def separable(x, i, l, r, prev, next_state):
    return ((2+x+i)*incoming(x,i,l)*outgoing(x,i,r)*
            preceding(i,prev)*following(x,next_state))


def separable_expected(x_dims, yz_dims):
    value = math.prod(2+x+i for x in range(3) for i in range(4))
    for x, dims in enumerate(x_dims):
        for i, dim in enumerate(dims):
            value *= sum(outgoing(x,i,s)*incoming(x+1,i,s)*weight1(x,i,s)
                         for s in range(dim))
    for x, dims in enumerate(yz_dims):
        for i, dim in enumerate(dims):
            value *= sum(following(x,s)*preceding((i+1)%4,s) for s in range(dim))
    return Fraction(value)


def dyadic_weight(x, i, s):
    return Fraction(weight1(x,i,s), 2)


def coupled_vertex(x, i, l, r, prev, next_state):
    return Fraction(1+(l+2*r+3*prev+5*next_state+11*i+13*x)%7, 2)


def zero_vertex(x, i, l, r, prev, next_state):
    if x == i == 0:
        return Fraction(0)
    return coupled_vertex(x, i, l, r, prev, next_state)


def full_graph_expected(x_dims, yz_dims, weight, vertex):
    """Directly enumerate configurations of all graph edges."""
    total = Fraction(0)
    choices = [
        list(product_indices(dims)) for dims in (*x_dims, *yz_dims)
    ]
    nx = len(x_dims)
    for assignment in itertools.product(*choices):
        x_states, ring_states = assignment[:nx], assignment[nx:]
        term = Fraction(1)
        for x, states in enumerate(x_states):
            for i, s in enumerate(states):
                term *= weight(x,i,s)
        for p, ring in enumerate(ring_states):
            left = (0,)*4 if p == 0 else x_states[p-1]
            right = (0,)*4 if p == nx else x_states[p]
            for i in range(4):
                term *= vertex(p,i,left[i],right[i],ring[(i-1)%4],ring[i])
        total += term
    return total


def fixtures():
    one = ((1,)*4,)
    rings_one = ((1,)*4, (1,)*4)
    x_dims = ((2,1,2,1), (1,2,1,2))
    yz_dims = ((2,3,1,2), (3,1,2,3), (1,2,3,2))
    small_ring = ((2,2,1,1), (1,2,2,1), (2,1,2,1))
    expected = full_graph_expected(x_dims, small_ring, dyadic_weight, coupled_vertex)
    return [
        Fixture("scalar-one-cube", one, rings_one, weight0, vertex0, Fraction(8467200)),
        Fixture("separable-two-cubes", x_dims, yz_dims, weight1, separable,
                separable_expected(x_dims,yz_dims)),
        Fixture("coupled-two-cubes", x_dims, small_ring, dyadic_weight, coupled_vertex, expected),
        Fixture("zero-two-cubes", x_dims, small_ring, dyadic_weight, zero_vertex, Fraction(0)),
    ]


def encode(value, mode, prime):
    value = Fraction(value)
    if mode == "MOD":
        return str(value.numerator * pow(value.denominator,-1,prime) % prime)
    return format(float(value), ".17g")


def input_text(fixture, mode, prime):
    rows = [f"{mode} {prime} {fixture.nx}"]
    for x, dims in enumerate(fixture.x_dims):
        rows.append(" ".join(map(str,dims)))
        for i, dim in enumerate(dims):
            rows.append(" ".join(encode(fixture.weight(x,i,s),mode,prime)
                                 for s in range(dim)))
    for p, dims in enumerate(fixture.yz_dims):
        rows.append(" ".join(map(str,dims)))
        for i in range(4):
            values = [encode(fixture.vertex(p,i,*state),mode,prime)
                      for state in product_indices(fixture.vertex_dims(p,i))]
            rows.append(str(len(values))+" "+" ".join(values))
    return "\n".join(rows)+"\n"


def run_executable(executable, path):
    return subprocess.run([str(executable),str(path)], check=False,
                          text=True, capture_output=True)


def validate_receipt(receipt, fixture, mode, prime, expected):
    if receipt["mode"] != mode or receipt["prime"] != prime or receipt["nx"] != fixture.nx:
        raise ValueError("receipt header mismatch")
    if receipt["x_dims"] != [list(d) for d in fixture.x_dims]:
        raise ValueError("receipt x dimensions mismatch")
    if receipt["yz_dims"] != [list(d) for d in fixture.yz_dims]:
        raise ValueError("receipt ring dimensions mismatch")
    shapes = [[math.prod(fixture.left_dims(p)), math.prod(fixture.right_dims(p))]
              for p in range(fixture.nx+1)]
    if receipt["slice_shapes"] != shapes:
        raise ValueError("receipt slice sizes mismatch")
    if mode == "MOD":
        if receipt["value"] != int(expected):
            raise ValueError("exact modular mismatch")
    else:
        if not math.isfinite(receipt["value"]):
            raise ValueError("nonfinite real contraction")
        if abs(receipt["value"]-expected) > (1e-10*abs(expected) if expected else 1e-12):
            raise ValueError("FP64 control mismatch")


def malformed_inputs(fixture):
    mod = input_text(fixture, "MOD", PRIMES[0]).split()
    real = input_text(fixture, "REAL", 0).split()
    first_weight = 3+4
    first_count = 3+sum(4+sum(d) for d in fixture.x_dims)+4
    mutations = {}
    for name, index, value, base in (
        ("wrong-prime", 1, "17", mod),
        ("negative-residue", first_weight, "-1", mod),
        ("excess-dimension", 3, "8", mod),
        ("wrong-count", first_count, str(int(mod[first_count])+1), mod),
        ("nan-real", first_weight, "nan", real),
    ):
        altered = base[:]
        altered[index] = value
        mutations[name] = altered
    mutations["truncated"] = mod[:-1]
    mutations["trailing"] = mod+["0"]
    return {name: " ".join(tokens)+"\n" for name,tokens in mutations.items()}


def main(args):
    args.scratch.mkdir(parents=True, exist_ok=True)
    executables = [("CPU_DIRECT",args.cpu.resolve())]
    if args.gpu:
        executables.append(("CUDA_SPLIT",args.gpu.resolve()))
    checks = []
    cases = fixtures()
    for fixture in cases:
        for mode, prime in MODES:
            file = args.scratch/f"{fixture.name}-{mode}-{prime}.txt"
            file.write_text(input_text(fixture,mode,prime))
            scalar = encode(fixture.expected,mode,prime)
            expected = int(scalar) if mode == "MOD" else float(scalar)
            receipts = []
            for engine, executable in executables:
                result = run_executable(executable,file)
                if result.returncode != 0:
                    raise ValueError(f"{engine} failed {fixture.name}: {result.stderr.strip()}")
                receipt = json.loads(result.stdout)
                if receipt["engine"] != engine:
                    raise ValueError("unexpected contraction engine identifier")
                validate_receipt(receipt,fixture,mode,prime,expected)
                receipts.append(receipt)
            if len(receipts) == 2 and mode == "REAL":
                if abs(receipts[0]["value"]-receipts[1]["value"]) > (1e-10*abs(expected) if expected else 1e-12):
                    raise ValueError("direct and split FP64 readers disagree")
            checks.append({
                "case": fixture.name, "mode": mode, "prime": prime,
                "expected_rational": str(fixture.expected), "expected": expected,
                "receipts": receipts,
            })

    rejected = []
    for name, malformed in malformed_inputs(cases[0]).items():
        file = args.scratch/f"malformed-{name}.txt"
        file.write_text(malformed)
        for engine, executable in executables:
            result = run_executable(executable,file)
            if result.returncode == 0:
                raise ValueError(f"{engine} accepted malformed fixture {name}")
            rejected.append({"case": name, "engine": engine, "error": result.stderr.strip()})
    return {"status": "PASS", "valid_cases": len(checks), "rejected": rejected, "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", type=Path, required=True)
    parser.add_argument("--gpu", type=Path)
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(main(args), allow_nan=False, indent=2))
