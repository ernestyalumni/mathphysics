#!/usr/bin/env python3
"""Independent ABI, fixture and output reader; never imports the producer."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
from fractions import Fraction as Q
from independent_gpu_math import (need,hex_q,directed_nonnegative,evaluate,compare_output,
                                  INVALID,NONPOSITIVE,UPPER_BAD,INCONSISTENT,PRECISION)

WIDTHS=(64,128,256)
ALL=INVALID|NONPOSITIVE|UPPER_BAD|INCONSISTENT


def rat(x):
    need(type(x) in (str,int),'expected exact rational')
    return Q(x)


def endpoints(x):
    if type(x) is list:
        need(len(x)==2,'bad interval');lo,hi=map(rat,x)
    else: lo=hi=rat(x)
    need(0<lo<=hi,'bad positive interval')
    return lo,hi


def masses(problem):
    # Reconstruct weighted/source-restored normalized interval bounds independently.
    w=list(map(endpoints,problem['weights']))
    table=problem['table'];ncol=len(table[0]);nrow=len(w)
    need(nrow==len(table) and all(len(row)==ncol for row in table),'bad table shape')
    need(sum(a for a,b in w)<=1<=sum(b for a,b in w),'unenclosed Haar normalization')
    if problem['table_kind']=='K':
        source=list(map(endpoints,problem['source_factor']))
        need(len(source)==nrow,'source factor count')
    else:
        need(problem['table_kind']=='F' and 'source_factor' not in problem,'bad source-weight schema')
        source=[(Q(1),Q(1))]*nrow
    columns=[]
    for j in range(ncol):
        products=[]
        for i in range(nrow):
            a,b=endpoints(table[i][j]);products.append((a*w[i][0]*source[i][0],b*w[i][1]*source[i][1]))
        lo_sum=sum(a for a,b in products);hi_sum=sum(b for a,b in products)
        columns.append([(directed_nonnegative(a/(a+hi_sum-b),False),directed_nonnegative(b/(b+lo_sum-a),True)) for a,b in products])
    return columns


def ordinary_queries(n):
    intervals=((Q(0),Q(1),Q(1,2)),(Q(0),Q(1,2),Q(1,4)),(Q(1,2),Q(1),Q(3,4)),
               (Q(1,8),Q(3,8),Q(1,4)),(Q(0),Q(1,2),Q(0)),(Q(1,2),Q(1),Q(1)),
               (Q(0),Q(1,2**51),Q(1,2**52)),(1-Q(1,2**51),Q(1),1-Q(1,2**52)))
    result=[(0,0,Q(0),Q(1),Q(1,2))]
    for j,k in itertools.combinations(range(n),2):
        result.extend((j,k,lo,hi,u) for lo,hi,u in intervals)
    if n>1: result.append((1,0,Q(1,4),Q(3,4),Q(1,2)))
    return result


def registered_cases(fixtures):
    need(fixtures['schema']=='glue6q-harmonic-controls-v1','wrong source fixture schema')
    cases=[]
    for item in fixtures['cases']:
        cols=masses(item['problem']);cases.append((item['name'],cols,ordinary_queries(len(cols))))
    large={'table_kind':'F','weights':['1/513']*513,
           'table':[[1+i%7,1+i%5,1+i%3] for i in range(513)]}
    cases.append(('strided-513',masses(large),ordinary_queries(3)))
    unit=(0,1,Q(0),Q(1),Q(1,2))
    for name,power in [('positive-product-underflow',600),('lower-endpoint-underflow',1100)]:
        tiny=str(Q(1,2**power));cols=masses({'table_kind':'F','weights':['1/2','1/2'],'table':[[tiny,tiny],[1,1]]})
        cases.append((name,cols,[unit]))
    symmetric=next(c for name,c,qs in cases if name=='symmetric')
    invalid=[list(column) for column in symmetric]
    invalid[0][0]=(Q(-1),invalid[0][0][1])
    cases.append(('invalid-mass',invalid,[unit]))
    cases.append(('invalid-query',symmetric,[(0,2,Q(0),Q(1),Q(1,2)),(0,1,Q(3,4),Q(1,4),Q(1,2))]))
    need(len(cases)==17 and sum(len(x[2]) for x in cases)==198,'registered counts')
    return cases


def strict_json(raw):
    def no_duplicates(items):
        obj={}
        for k,v in items:
            need(k not in obj,'duplicate JSON key');obj[k]=v
        return obj
    def no_nonfinite(const): raise ValueError('nonfinite JSON number')
    return json.loads(raw,object_pairs_hook=no_duplicates,parse_constant=no_nonfinite)


def metadata(name):
    if name=='positive-product-underflow': return NONPOSITIVE,INVALID|UPPER_BAD|INCONSISTENT,True,False,False
    if name=='lower-endpoint-underflow': return NONPOSITIVE|UPPER_BAD,INVALID|INCONSISTENT,True,False,False
    if name=='invalid-mass': return INVALID|NONPOSITIVE,0,False,True,False
    if name=='invalid-query': return INVALID,NONPOSITIVE|UPPER_BAD|INCONSISTENT,False,True,False
    return 0,ALL,False,False,True


def input_and_oracle(fixtures_raw,input_raw,oracle_raw):
    cases=registered_cases(strict_json(fixtures_raw));oracle=strict_json(oracle_raw)
    need(set(oracle)=={'schema','block_sizes','normal_precision_tolerance','cases'},'oracle keys')
    need(oracle['schema']=='glue6q-gpu-oracle-v1' and oracle['block_sizes']==list(WIDTHS),'oracle schema/widths')
    need(rat(oracle['normal_precision_tolerance'])==PRECISION,'wrong precision bound')
    need(len(oracle['cases'])==17,'oracle case count')
    tokens=iter(input_raw.decode('utf-8').split())
    def take():
        try: return next(tokens)
        except StopIteration as error: raise ValueError('truncated ABI input') from error
    need(take()=='GLUE6Q_GPU_CONTROL_V1' and int(take())==17,'ABI version/case count')
    expected={}
    for (name,cols,queries),record in zip(cases,oracle['cases']):
        ncol,nrow=len(cols),len(cols[0]);nqueries=len(queries)
        need((take(),int(take()),int(take()),int(take()))==(name,nrow,ncol,nqueries),'wrong ABI dataset metadata')
        need(set(record)=={'name','rows','columns','queries'},'oracle dataset keys')
        need((record['name'],record['rows'],record['columns'],len(record['queries']))==(name,nrow,ncol,nqueries),'wrong oracle dataset metadata')
        actual_cols=[]
        for column in cols:
            actual=[(hex_q(take()),hex_q(take())) for _ in range(nrow)]
            need(actual==column,'ABI mass endpoints differ from independently normalized directed data')
            actual_cols.append(actual)
        for qid,(query,item) in enumerate(zip(queries,record['queries'])):
            first,second,lo,hi,u=query
            need(int(take())==qid,'ABI query ID dropped/reordered')
            need((int(take()),int(take()),hex_q(take()),hex_q(take()),hex_q(take()))==query,'ABI query mismatch')
            need(set(item)=={'query_id','first','second','lo','hi','witness','required_flags','forbidden_flags','positive_lower','fail_closed','normal_precision','exact_lower','exact_upper'},'oracle query keys')
            need(item['query_id']==qid and (item['first'],item['second'],hex_q(item['lo']),hex_q(item['hi']),hex_q(item['witness']))==query,'oracle query disagrees with ABI')
            required,forbidden,positive,fail,normal=metadata(name)
            need((item['required_flags'],item['forbidden_flags'],item['positive_lower'],item['fail_closed'],item['normal_precision'])==(required,forbidden,positive,fail,normal),'oracle altered flag/precision expectation')
            lower,upper,flags=evaluate(actual_cols,*query)
            need((rat(item['exact_lower']),rat(item['exact_upper']))==(lower,upper),'oracle rational bound disagrees')
            need(flags&required==required and flags&forbidden==0,'independent grid rounding disagrees with flags')
            for width in WIDTHS: expected[name,qid,width]=(lower,upper,flags,positive,normal)
    need(next(tokens,None) is None,'extra ABI records')
    need(len(expected)==594,'incomplete keyed oracle')
    return expected


def verify_results(expected,raw):
    reader=csv.reader(raw.decode('utf-8').splitlines(),delimiter='\t',strict=True)
    need(next(reader,None)==['case','query_id','block_size','lower_h_hex','upper_h_hex','flags'],'result header')
    seen=set();max_loss=Q(0);max_excess=Q(0)
    for row in reader:
        need(len(row)==6,'wrong TSV width')
        name,qid,width,lo,hi,flags=row
        key=(name,int(qid),int(width))
        need(key in expected and key not in seen,'unknown/duplicate GPU record')
        seen.add(key)
        lower,upper,eflags,positive,normal=expected[key]
        gpu_lo,gpu_hi=hex_q(lo),hex_q(hi)
        compare_output(gpu_lo,gpu_hi,int(flags),lower,upper,eflags,positive,normal)
        if normal:
            max_loss=max(max_loss,lower-gpu_lo);max_excess=max(max_excess,gpu_hi-upper)
    need(seen==set(expected),'missing GPU records')
    return {'records':len(seen),'max_normal_loss':str(max_loss),'max_normal_excess':str(max_excess)}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixtures',type=Path);p.add_argument('input',type=Path);p.add_argument('oracle',type=Path)
    p.add_argument('--results',type=Path)
    args=p.parse_args()
    raw=args.fixtures.read_bytes(),args.input.read_bytes(),args.oracle.read_bytes()
    expected=input_and_oracle(*raw)
    receipt={'status':'PASS','datasets':17,'query_count':198,'expected_records':594,
             'fixtures_sha256':hashlib.sha256(raw[0]).hexdigest(),'input_sha256':hashlib.sha256(raw[1]).hexdigest(),
             'oracle_sha256':hashlib.sha256(raw[2]).hexdigest()}
    if args.results is not None:
        results=args.results.read_bytes();receipt['results_sha256']=hashlib.sha256(results).hexdigest()
        receipt['comparison']=verify_results(expected,results)
    else: receipt['comparison']=None
    print(json.dumps(receipt,sort_keys=True,indent=2))
