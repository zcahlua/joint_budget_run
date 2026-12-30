"""Deterministic six-axis exact feasibility with explicit unknowns."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from collections import Counter
import hashlib
from math import isqrt, prod
from pathlib import Path
import subprocess

BASE=Path(__file__).resolve().parent
SCALE=10**12
# continuous uses 1=omit and 2=exact, negative b denotes a uniform probe
MODES={'cont3':(3,0),'free4':(4,4),'joint4':(3,4),'joint3':(3,3),
       'cont2':(2,0),'cont4':(4,0),'uniform11':(3,-12),'uniform12':(3,-16)}
FIXED=Q(2950,3941)

def canonical(seq):
    seen={}
    return tuple(seen.setdefault(key,len(seen)) for key in seq)

def views(adj):
    c=tuple(0 for _ in adj)
    ret=[c]
    while True:
        nx=canonical((c[v],tuple(sorted(c[i] for i in adj[v]))) for v in range(len(adj)))
        if nx==c:return ret
        c=nx;ret.append(c)

@lru_cache(None)
def domain(mode):
    w,b=MODES[mode]
    if b<=0:return sorted(set(permutations((2,)*w+(1,)*(6-w))),reverse=True)
    # A dominated profile can be replaced simultaneously throughout one role.
    def generate(prefix,cap,left,active):
        if len(prefix)==6:
            den=prod(prefix)
            if any((i>1 or active<w) and den//i*(i+1)<=2**b for i in prefix):return
            yield tuple(prefix);return
        for i in range(min(cap,left) if active<w else 1,0,-1):
            yield from generate(prefix+[i],i,left//i,active+int(i>1))
    words=set()
    for p in generate([],2**b,2**b,0):words.update(permutations(p))
    return sorted(words,key=lambda v:(-sum(i>1 for i in v),sum((Q(1,i) for i in v),Q(0)),tuple(-i for i in v)))

@lru_cache(16384)
def costs(mode,theta):
    r=1+theta/25
    b=MODES[mode][1]
    if b==0:return (Q(1),Q(0))
    if b<0:return (Q(1),(r-1)/(r**(-b)-1))
    return tuple((r-1)/(r**n-1) for n in range(1,2**b+1))

@lru_cache(10000)
def radical(n):
    root,key=1,1
    i=2
    while i*i<=n:
        while n%(i*i)==0:n//=i*i;root*=i
        if n%i==0:key*=i;n//=i
        i+=1
    return root,key*n

def interval(c,key,scale):
    a=c.numerator*scale;b=c.denominator
    f=isqrt(a*a*key)//b
    u=f+int(f*f*b*b!=a*a*key)
    return (f,u) if a>=0 else (-u,-f)

def sign(terms):
    active=[(key,c) for key,c in terms.items() if c]
    if not active:return 0
    for bits in (48,96,192,384,768):
        lo=hi=0
        for key,c in active:
            l,h=interval(c,key,1<<bits);lo+=l;hi+=h
        if hi<0:return -1
        if lo>0:return 1
    return None

def graph_data(adj,view):
    if len(adj)!=len(view) or not adj or tuple(view)!=canonical(view):raise ValueError('invalid views')
    rows=set()
    for i,nb in enumerate(adj):
        if i in nb or len(set(nb))!=len(nb) or any(v<0 or v>=len(adj) or i not in adj[v] for v in nb):
            raise ValueError('need simple undirected graph')
        rows.add((len(nb)+1,tuple(sorted(Counter((view[v],len(adj[v])+1) for v in nb).items()))))
    return (max(view)+1,tuple(sorted(rows)))

def row_sign(row,theta,table,fs,j):
    d,edges=row
    terms=Counter({1:-theta})
    for (color,e),cnt in edges:
        root,key=radical(d*e)
        terms[key]+=cnt*root*(fs[table[color][j]-1]-theta)/e
    return sign(terms)

def verify(adj,view,theta,mode,table,cap=5):
    """Physical-row replay, without grouping identical rows."""
    if len(table)!=max(view)+1 or len(set(map(tuple,table)))>cap:raise ValueError('role count')
    if any(tuple(p) not in domain(mode) for p in table):raise ValueError('profile')
    fs=costs(mode,theta)
    for i,nb in enumerate(adj):
        row=(len(nb)+1,tuple(((view[v],len(adj[v])+1),1) for v in nb))
        for j in range(6):
            z=row_sign(row,theta,table,fs,j)
            if z is None or z>0:return False
    return True

@lru_cache(50000)
def piece(d,e,cnt,mode,theta):
    return tuple(interval((f-theta)*cnt/e,d*e,SCALE) for f in costs(mode,theta))

def encode(data,theta,mode,cap,limit,side=0):
    m,rows=data
    words=domain(mode);fs=costs(mode,theta)
    w,b=MODES[mode]
    start=interval(-theta,1,SCALE)[side]
    final=[]
    for d,edges in rows:
        block={}
        for (v,e),cnt in edges:
            col=block.setdefault(v,[0]*len(fs))
            for j,c in enumerate(piece(d,e,cnt,mode,theta)):col[j]+=c[side]
        if start+sum(c[0] for c in block.values())<=0:continue
        if abs(start)+sum(max(map(abs,c)) for c in block.values())>10**17:
            raise OverflowError("integer enclosure too large")
        final.append([len(block),start]+[a for v,c in sorted(block.items()) for a in (v,*c)])
    header=[m,cap,w,max(0,b),limit,len(words),len(final),len(fs)]
    values=header+[x-1 for word in words for x in word]+[x for row in final for x in row]
    return (' '.join(map(str,values))+'\n').encode('ascii')

class Engine:
    def __init__(self,binary=None):
        self.proc=subprocess.Popen([str(binary or BASE/'build'/'search')],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    def close(self):
        if not self.proc.stdin.closed:self.proc.stdin.close()
        if self.proc.wait()!=0:raise RuntimeError('solver exited abnormally')
        self.proc.stdout.close()
    def __enter__(self):return self
    def __exit__(self,*args):self.close()
    def decide(self,data,theta,mode,cap,limit):
        theta=Q(theta)
        if not (0<theta<1 and cap>=1 and 0<limit<10**13):raise ValueError("decision bounds")
        m,rows=data; attempts=[]
        result=dict(mode=mode,theta=str(theta),limit=limit,cap=cap,attempts=attempts,status='unknown')
        for side in (0,1):
            blob=encode(data,theta,mode,cap,limit,side)
            self.proc.stdin.write(blob);self.proc.stdin.flush()
            reply=self.proc.stdout.readline()
            if not reply:raise RuntimeError('solver stopped')
            status,nodes,trials,*idx=map(int,reply.split())
            attempts.append(dict(side=('lower','upper')[side],digest=hashlib.sha256(blob).hexdigest(),nodes=nodes,trials=trials,result=status))
            if status==0:
                if side==0:result['status']='no'
                else:result['reason']='boundary'
                break
            if status==-1:result['reason']='node_limit';break
            if status!=1 or len(idx)!=m:raise RuntimeError('bad solver reply')
            fs=costs(mode,theta)
            table=[domain(mode)[i] for i in idx]
            exact=all(row_sign(row,theta,table,fs,j) in (0,-1) for row in rows for j in range(6))
            if exact:
                result.update(status='yes',profiles=[list(t) for t in table])
                break
            if side:result['reason']='boundary'
        return result

