# independent check of Lemma 1 of YM-GLUE12 from its table: one S link in every plaquette, S = disjoint straight lines through all sites, four translates partition the links
import itertools
T={1:"0000 1000 0111 1111",2:"0010 0110 1001 1101",3:"0001 0011 1100 1110",4:"0100 0101 1010 1011"}
d={tuple(map(int,s)):k-1 for k,v in T.items() for s in v.split()}; assert len(d)==16
par=lambda x:tuple(c%2 for c in x); e=lambda x,m,s=1:tuple(c+(s if i==m else 0) for i,c in enumerate(x))
inS=lambda x,m:d[par(x)]==m            # link from x in positive direction m
sites=list(itertools.product(range(2),repeat=4))
ok1=all(sum([inS(x,m),inS(e(x,m),n),inS(e(x,n),m),inS(x,n)])==1 for x in sites for m in range(4) for n in range(m+1,4))
ok2=all(d[par(e(x,d[x]))]==d[x] for x in sites)      # the line continues straight on, so each site has exactly the two S links of its line
ok3=all(sum(inS(x,m) or False for m in range(4))+sum(inS(e(x,m,-1),m) for m in range(4))==2 for x in sites)
sh=[(0,0,0,0),(1,1,0,0),(1,0,1,0),(0,1,1,0)]
ok4=all(sum(inS(tuple(a+b for a,b in zip(x,s)),m) for s in sh)==1 for x in sites for m in range(4))
col=lambda x,m:[i for i,s in enumerate(sh) if inS(tuple(a+b for a,b in zip(x,s)),m)][0]
ok5=all(len({col(x,m),col(e(x,m),n),col(e(x,n),m),col(x,n)})==4 for x in sites for m in range(4) for n in range(m+1,4))
print('one S link per plaquette',ok1,'| lines straight',ok2,'| two S links at each site',ok3,'| four translates partition the links',ok4,'| no color repeats in a plaquette',ok5)
