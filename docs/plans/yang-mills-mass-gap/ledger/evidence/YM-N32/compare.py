import json, sys
p=json.load(open(sys.argv[1]))
o=json.load(open(sys.argv[2]))
o['haar_spectrum']=[next((x['multiplicity'] for x in o['haar_spectrum'] if x['eigenvalue']==i),0) for i in range(max(x['eigenvalue'] for x in o['haar_spectrum'])+1)]
for row in p['weights']:
    row.pop('sum_decimal',None)
assert p==o, [(k,p[k],o.get(k)) for k in p if p[k]!=o.get(k)]
print('Matched dimension',p['dimension'],'exact quotient states',p['states'],'all spectra/classes/weights/ratios')
