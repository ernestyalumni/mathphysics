"""Exact Z2 short-side purity using the Walsh transform on spatial gauge orbits."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from math import isqrt
from pathlib import Path

import numpy as np

src = Path(__file__).resolve().parents[1] / "YM-R13/check_z2_information.py"
spec = spec_from_file_location("z2_transfer_control", src)
z2 = module_from_spec(spec)
spec.loader.exec_module(z2)


def walsh(values):
    """Unnormalized XOR Fourier transform, performed only with exact integers."""
    out = np.array(values, dtype=object, copy=True)
    width = 1
    while width < len(out):
        blocks = out.reshape((-1, 2*width))
        left = blocks[:, :width].copy()
        right = blocks[:, width:].copy()
        blocks[:, :width] = left+right
        blocks[:, width:] = left-right
        width *= 2
    return out


class Slice:
    def __init__(self, sides):
        states, gauge, faces, edges = z2.spatial_orbits(sides)
        bits = np.array(states,dtype=np.uint32)
        byte_counts = np.array([i.bit_count() for i in range(256)],dtype=np.uint8)

        def counts(words):
            return byte_counts[words.view(np.uint8).reshape((-1,4))].sum(axis=1,dtype=np.uint8)

        self.volume = len(states)
        self.gauge_order = len(gauge)
        self.edges = edges
        self.faces = len(faces)
        self.magnetic = sum((counts(bits & np.uint32(f)) % 2).astype(np.int16) for f in faces)
        histogram = np.zeros((len(states),edges+1),dtype=np.int16)
        index = np.arange(len(states))
        for cocycle in gauge:
            histogram[index, counts(bits ^ np.uint32(cocycle))] += 1
        assert (histogram.sum(axis=1)==self.gauge_order).all()
        self.histogram = histogram.astype(object)

    def traces(self, t):
        a,b = t.numerator,t.denominator
        electric = np.array([a**w*b**(self.edges-w) for w in range(self.edges+1)],dtype=object)
        spatial = np.array([a**w*b**(self.faces-w) for w in range(self.faces+1)],dtype=object)
        potential = spatial[self.magnetic]
        kinetic = self.histogram @ electric
        first = int(kinetic[0])*sum(potential)
        magnetic_modes = walsh(potential)
        kinetic_modes = walsh(kinetic*kinetic)
        doubled,rem = divmod(sum(magnetic_modes*magnetic_modes*kinetic_modes),self.volume)
        assert rem==0 and 0 < doubled <= first*first
        normalizer = self.volume*self.gauge_order*b**(self.edges+self.faces)
        return int(first),int(doubled),normalizer


@lru_cache(None)
def direct_histogram(sides):
    sites = tuple(product(*(range(l) for l in sides)))
    index = {x:i for i,x in enumerate(sites)}
    def edge(x,i):
        return 1 << (4*index[x]+i)
    def step(x,i):
        y=list(x)
        y[i]=(y[i]+1)%sides[i]
        return tuple(y)
    faces=[edge(x,i)^edge(step(x,i),j)^edge(step(x,j),i)^edge(x,j)
           for x in sites for i,j in combinations(range(4),2)]
    assert 4*len(sites)<=16
    return Counter(sum((state&f).bit_count()%2 for f in faces) for state in range(1<<(4*len(sites))))


def controls():
    dense_matches = direct_matches = 0
    for sides in ((1,1,1),(2,1,1),(2,2,1)):
        slice_ = Slice(sides)
        for t in (Fraction(1),Fraction(1,4),Fraction(4,9)):
            first,doubled,norm = slice_.traces(t)
            matrix,scale=z2.transfer(sides,isqrt(t.numerator),isqrt(t.denominator))
            assert Fraction(first,norm)==Fraction(int(matrix.trace()),scale)
            assert Fraction(doubled,norm*norm)==Fraction(int((matrix*matrix.T).sum()),scale*scale)
            dense_matches+=2
            for period,num,den in ((1,first,norm),(2,doubled,norm*norm)):
                if 4*period*np.prod(sides)>16:
                    continue
                hist=direct_histogram((*sides,period))
                assert Fraction(num,den)==sum(count*t**w for w,count in hist.items())/sum(hist.values())
                direct_matches+=1
    print("dense matched partition functions",dense_matches,"raw-link enumeration matches",direct_matches)


def cube():
    slice_=Slice((2,2,2))
    print("j\tt\tcost_lower\tcost_upper\tclassification\tpurity")
    for j in range(112,129):
        t=Fraction(j,128)
        first,doubled,_=slice_.traces(t)
        low,high=z2.cost_interval(first,doubled)
        old=Fraction(1,80)
        wider=Fraction(1,45)
        if high<=old:
            label="both"
        elif low>old and high<wider:
            label="wider only"
        elif low>wider:
            label="above both"
        else:
            raise ArithmeticError("a comparison needs a finer enclosure")
        purity = Fraction(doubled,first*first)
        # log(y) <= y-1 applied to y=P and y=1/P gives this rational bracket.
        lower_rational, upper_rational = 1-purity, 1/purity-1
        if label == "both":
            assert upper_rational <= old
        elif label == "wider only":
            assert old < lower_rational and upper_rational < wider
        else:
            assert wider < lower_rational
        print(j,t,low,high,label,purity,sep="\t",flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("controls","cube"))
    if parser.parse_args().mode=="controls":
        controls()
    else:
        cube()
