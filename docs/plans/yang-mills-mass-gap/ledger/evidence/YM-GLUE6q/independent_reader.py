#!/usr/bin/env python3
"""GLUE6q fixture adapter; arithmetic is in the frozen independent_math.py.

Schema/field names were read from 691682df8 after freezing the arithmetic module,
not inferred from produced certificates. No producer optimizer or verifier imported.
"""
from argparse import ArgumentParser
from copy import deepcopy
from itertools import combinations, islice
from pathlib import Path
import json
from fractions import Fraction as Q

from independent_math import (normalize, check_cap, require, rat, replay,
                              lower_at, lower_interval, upper_at, fixtures_expected)


def verify(problem, c):
    require(c['schema']=='glue6q-harmonic-overlap-v1','unexpected schema')
    cols=normalize(problem)
    expected=list(islice(combinations(range(len(cols)),2),problem['max_pairs']))
    require(type(c['column_count']) is int and c['column_count']==len(cols), 'false column count')
    require(c['pair_count']==len(cols)*(len(cols)-1)//2, 'false total pair count')
    require(c['examined_pairs']==len(expected), 'false examined count')
    require(check_cap(c['splits'])<=problem['max_splits'], 'false split count')
    require([tuple(p['pair']) for p in c['pairs']]==expected,'wrong examined prefix')
    canonical=[]
    for p in c['pairs']:
        j,k=p['pair']; leaves=[]
        for leaf in p['intervals']:
            lo,hi,bound=map(rat,(leaf['lo'],leaf['hi'],leaf['lower']))
            proof=leaf['proof']
            position=None
            if proof=='endpoint':
                expected_lower=lower_interval(cols,j,k,lo,hi)
            else:
                position={'increasing':lo,'decreasing':hi}.get(proof)
                if proof=='stationary':
                    position=rat(leaf['stationary'])
                    require(lo<=position<=hi,'stationary point outside leaf')
                require(position is not None, 'unregistered proof')
                expected_lower=lower_at(cols,j,k,position)
            require(bound==expected_lower,'false claimed leaf lower')
            leaves.append((lo,hi,proof,position,bound))
        canonical.append((j,k,leaves))
    require(sum(len(x[2]) for x in canonical)<=len(expected)+c['splits'],'too many leaves')
    j,k=c['witness']['pair']; u=rat(c['witness']['u']); upper=rat(c['witness']['upper_h'])
    require(type(j) is int and type(k) is int and 0<=j<len(cols) and 0<=k<len(cols) and 0<=u<=1,'bad witness indices')
    require(upper==upper_at(cols,j,k,u),'false upper witness')
    canonical_c={'pairs':canonical,'floor':c['all_pairs_floor'],'witness':(j,k,u,upper),
                 'h':c['h_min'],'q':c['q_finite'],'relative_factor':c['relative_factor'],
                 'corrected':c['q_corrected'],'status':c['status']}
    return replay(problem,canonical_c)


def verify_export(problem, export):
    columns=normalize(problem)
    require(export['schema']=='glue6q-binary64-mass-v1','binary64 schema')
    require(export['layout']=='column-major' and export['column_count']==len(columns), 'binary64 layout')
    require(export['row_count']==len(columns[0]),'binary64 row count')
    exact=[entry for col in columns for entry in col]
    lower,upper=export['mass_lower_hex'],export['mass_upper_hex']
    require(len(lower)==len(upper)==len(exact),'binary64 array size')
    for (a,b),lo_hex,hi_hex in zip(exact,lower,upper):
        lo,hi=Q.from_float(float.fromhex(lo_hex)),Q.from_float(float.fromhex(hi_hex))
        require(0<=lo<=a<=b<=hi,'binary64 endpoint not enclosed')
    return len(exact)


def read(path):
    return json.loads(path.read_text())


def reject(problem,c):
    try:
        verify(problem,c)
    except (ValueError,KeyError,TypeError,IndexError,ZeroDivisionError) as error:
        return str(error)
    raise ValueError('invalid case or altered certificate accepted')


def run(fixtures, output, exports):
    cases=read(fixtures)['cases']
    problems,certs,results={},{},{}
    for fixture in cases:
        name,problem=fixture['name'],fixture['problem']
        cert=read(output/f'{name}.json')
        problems[name],certs[name]=problem,cert
        qlo,qhi,corrected=verify(problem,cert)
        fixtures_expected(problem,name,qlo,qhi,corrected,cert['status'])
        results[name]={'q_finite':[str(qlo),str(qhi)],'q_corrected':list(map(str,corrected)),
                       'status':cert['status'],'export_verified':False}
        if exports is not None:
            results[name]['export_verified']=verify_export(problem,read(exports/f'{name}.json'))
    base=certs['symmetric']; mutations=[]
    altered=deepcopy(base); altered['pairs'][0]['intervals']=[]
    mutations.append(('missing-leaf',problems['symmetric'],altered))
    altered=deepcopy(base); altered['pairs'][0]['intervals'][0]['lower']='1'
    mutations.append(('false-lower',problems['symmetric'],altered))
    altered=deepcopy(base); altered['witness']['upper_h']='1/2'
    mutations.append(('false-witness',problems['symmetric'],altered))
    altered=deepcopy(certs['zero-split-cap']); altered['pairs'][0]['intervals'][0]['proof']='increasing'
    mutations.append(('false-monotonicity',problems['zero-split-cap'],altered))
    altered=deepcopy(certs['relative-error-transfer']);altered['q_corrected']=altered['q_finite']
    mutations.append(('missing-relative-error',problems['relative-error-transfer'],altered))
    altered=deepcopy(certs['multi-column']);altered['pairs'].pop()
    mutations.append(('missing-pair',problems['multi-column'],altered))
    altered=deepcopy(problems['source-factor-retained']);altered.pop('source_factor')
    mutations.append(('missing-source-factor',altered,base))
    altered=deepcopy(problems['symmetric']);altered['table'][0][0]=0
    mutations.append(('zero-entry',altered,base))
    altered=deepcopy(problems['symmetric']);altered['weights'][0]=0.5
    mutations.append(('floating-input',altered,base))
    return {'cases':results,'rejected_mutations':{name:reject(p,c) for name,p,c in mutations}}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('fixtures',type=Path);parser.add_argument('certificate_dir',type=Path)
    parser.add_argument('--exports',type=Path)
    args=parser.parse_args()
    print(json.dumps(run(args.fixtures,args.certificate_dir,args.exports),indent=2,sort_keys=True))
