"""Fixed graph recipes. Labels, attributes and planted memberships are hidden."""
import hashlib, json, math, random, zipfile
from pathlib import Path
from fractions import Fraction
from decision import canonical

URL="https://www.chrsmrrs.com/graphkerneldatasets/MUTAG.zip"

def graph(n,edges):
    g=[set() for _ in range(n)]
    if n<1:raise ValueError('empty graph')
    for a,b in edges:
        if not (0<=a<n and 0<=b<n):raise ValueError('edge out of range')
        if a!=b:g[a].add(b);g[b].add(a)
    return [sorted(nb) for nb in g]

def digest(g):
    return hashlib.sha256(json.dumps(g,separators=(',',':')).encode()).hexdigest()

def tu_graphs(path,expect=188):
    path=Path(path)
    files=['MUTAG_graph_indicator.txt','MUTAG_A.txt']
    if path.is_dir():
        payload=[(path/name).read_bytes() for name in files]
    else:
        with zipfile.ZipFile(path) as z:
            payload=[]
            for name in files:
                hits=[x for x in z.infolist() if x.filename.split('/')[-1]==name]
                if len(hits)!=1 or hits[0].file_size>16000000:raise ValueError('invalid TU archive')
                payload.append(z.read(hits[0]))
    gid=[int(x) for x in payload[0].decode('utf-8-sig').splitlines() if x.strip()]
    if set(gid)!=set(range(1,expect+1)):raise ValueError('expected complete TU graph IDs')
    groups=[[] for _ in range(expect)];local=[]
    for v,k in enumerate(gid):
        local.append(len(groups[k-1]));groups[k-1].append(v)
    edges=[[] for _ in groups]
    for line in payload[1].decode('utf-8-sig').splitlines():
        if not line.strip():continue
        u,v=[int(x)-1 for x in line.replace(',',' ').split()]
        if not (0<=u<len(gid) and 0<=v<len(gid) and gid[u]==gid[v]):raise ValueError('invalid TU edge')
        edges[gid[u]-1].append((local[u],local[v]))
    if expect==188:
        if len(gid)!=3371 or sum(map(len,edges))!=7442:
            raise ValueError('unexpected MUTAG count: need 3371 nodes / 7442 directed entries')
        for group in edges:
            edgeset=set(group)
            if len(edgeset)!=len(group) or any(x==y or (y,x) not in edgeset for x,y in group):
                raise ValueError('expected symmetric loopless TU MUTAG source')
    for k,nodes in enumerate(groups):
        yield graph(len(nodes),edges[k])

def clique_chain(blocks,size):
    edges=[]
    for k in range(blocks):
        a=k*size
        edges.extend((a+i,a+j) for i in range(size) for j in range(i))
        if k:edges.append((a-size,a))
    return graph(blocks*size,edges)

def rewire(g,seed):
    rng=random.Random(seed)
    es=[(i,j) for i,nb in enumerate(g) for j in nb if i<j]
    present=set(es);accepted=0
    if len(es)<2:return g,0
    for _ in range(10*len(es)):
        u,v=rng.sample(range(len(es)),2)
        a,b=es[u];c,d=es[v]
        if len({a,b,c,d})!=4:continue
        if rng.randrange(2):c,d=d,c
        x,y=tuple(sorted((a,c))),tuple(sorted((b,d)))
        if x in present or y in present:continue
        present.remove(es[u]);present.remove(es[v])
        es[u]=x;es[v]=y;present.update([x,y]);accepted+=1
    out=graph(len(g),es)
    if list(map(len,out))!=list(map(len,g)):raise RuntimeError('switch changed degrees')
    return out,accepted

def cases(groups,seed,replicates,mutag=None):
    if 'mutag' in groups:
        if mutag is None:raise ValueError('provide --mutag /path/to/MUTAG.zip or TU text directory')
        for i,g in enumerate(tu_graphs(mutag),1):
            yield 'mutag-%03d'%i,'mutag',g,dict(tu_id=i)
    if 'sparse' in groups:
        for n in (20,28,36,44,50):
            for typ in ['path','cycle','binarytree','ladder']:
                if typ=='binarytree':es=[(i,(i-1)//2) for i in range(1,n)]
                elif typ=='ladder':es=[(i,i+2) for i in range(n-2)]+[(i,i+1) for i in range(0,n,2)]
                else:es=[(i,i+1) for i in range(n-1)]+([(n-1,0)] if typ=='cycle' else [])
                yield '%s-%02d'%(typ,n),'sparse',graph(n,es),dict(family=typ)
    if 'community' in groups:
        for size in (4,5,6):
            for blocks in (5,7,8):
                name='chain-k%d-b%d'%(size,blocks)
                g=clique_chain(blocks,size)
                yield name,'chain',g,dict(size=size,blocks=blocks)
                rg,count=rewire(g,seed+blocks*100+size)
                yield name+'-switch','chain_switch',rg,dict(parent=name,accepted=count)
        for n in (24,36,48):
            for intra,inter in ((55,8),(85,4)):
                for i in range(replicates):
                    key=seed+n*100000+intra*1000+i
                    rng=random.Random(key)
                    es=[(u,v) for u in range(n) for v in range(u)
                        if rng.randrange(100)<(intra if u//(n//3)==v//(n//3) else inter)]
                    g=graph(n,es)
                    name='sbm-n%d-p%d-s%03d'%(n,intra,i)
                    yield name,'sbm',g,dict(seed=key,blocks=3,p_in=intra,p_out=inter)
                    rg,count=rewire(g,key+7000000)
                    yield name+'-switch','sbm_switch',rg,dict(parent=name,accepted=count)

def features(g,part):
    a=[];b=[];c=[];tri=wedges=0
    for i,row in enumerate(g):
        d=len(row)+1
        ws=[math.sqrt(d/(len(g[v])+1)) for v in row]
        z=sum(ws);shared=sum(w for w,v in zip(ws,row) if part[v]==part[i])
        a.append(z/(1+z));b.append(shared/(1+z));c.append(shared/z if z else 0)
        tri+=sum(len(set(row)&set(g[v])) for v in row)
        wedges+=len(row)*(len(row)-1)
    seen=set();nc=0
    for i in range(len(g)):
        if i in seen:continue
        stack=[i];nc+=1
        while stack:
            v=stack.pop()
            if v not in seen:seen.add(v);stack.extend(g[v])
    return dict(n=len(g),m=sum(map(len,g))//2,components=nc,delta=max(map(len,g)),
                unknown_max=max(a),unknown_mean=sum(a)/len(g),
                same_view_mass_max=max(b),same_view_mass_mean=sum(b)/len(g),
                intra_unknown_mean=sum(c)/len(g),transitivity=tri/wedges if wedges else 0)

def proxy(g):
    return canonical((len(row),sum((Fraction(1,1+len(g[v])) for v in row),Fraction())/max(1,len(row))) for row in g)

