"""Exact decisions at predeclared grid points. No interpolation of negatives."""
from fractions import Fraction as Q
from decision import views, graph_data, FIXED, verify
from topology import proxy, features

YES,NO,UNK='yes','no','unknown'
MODES=('cont3','free4','joint4')
GRID=sorted(set([Q(i,40) for i in range(10,36)]+[FIXED,Q(150,197),Q(50,99)]))

def tri_and(*v):return NO if NO in v else UNK if UNK in v else YES
def tri_or(values):
    vals=set(values)
    return YES if YES in vals else UNK if UNK in vals else NO
def opposite(x):return {YES:NO,NO:YES,UNK:UNK}[x]

def first(seq):
    hi=next((i for i,x in enumerate(seq) if x==YES),None)
    lo=max([i+1 for i,x in enumerate(seq) if x==NO]+[0])
    if hi is not None and lo>hi:raise RuntimeError('inconsistent first-round bounds')
    return str(hi) if lo==hi else 'inf' if lo==len(seq) else '%d..%s'%(lo,'inf' if hi is None else hi)

def classify(mat):
    c,f,j=[mat[m] for m in MODES]
    gap_by_l=[tri_and(u,v,opposite(w)) for u,v,w in zip(c,f,j)]
    gap=tri_or(gap_by_l)
    return dict(L_cont3=first(c),L_free4=first(f),L_joint4=first(j),
                conflict_L2=gap_by_l[min(2,len(j)-1)],gap=gap,
                recovered=tri_and(gap,j[-1]),persistent=tri_and(gap,opposite(j[-1])),
                witness_depth=next((i for i,t in enumerate(gap_by_l) if t==YES),None))

def scan(g,engine,limit,grid=GRID,cap=5):
    grid=tuple(sorted(set(grid)))
    if not grid or any(not 0<t<1 for t in grid):raise ValueError('theta')
    parts=views(g);D=len(parts)
    data=[graph_data(g,v) for v in parts]
    mat={m:[[UNK]*len(grid) for _ in range(D)] for m in MODES}
    cert=[];features2=features(g,parts[min(D-1,2)])
    def mark(m,l,i,status):
        if status==UNK:return
        modes=MODES if (m=='joint4' and status==YES) else (
            (m,'joint4') if status==NO and m!='joint4' else (m,))
        for u in modes:
            for a in (range(l,D) if status==YES else range(l+1)):
                for z in (range(i,len(grid)) if status==YES else range(i+1)):
                    if mat[u][a][z] not in (UNK,status):raise RuntimeError('monotonicity failure')
                    mat[u][a][z]=status
    def threshold(m,l):
        todo=[(0,len(grid)-1)]
        while todo:
            a,b=todo.pop()
            while a<=b and mat[m][l][a]!=UNK:a+=1
            while a<=b and mat[m][l][b]!=UNK:b-=1
            if b<a:continue
            mid=(a+b)//2
            dec=engine.decide(data[l],grid[mid],m,cap,limit)
            cert.append(dict(depth=l,**dec));mark(m,l,mid,dec['status'])
            todo.extend([(a,mid-1),(mid+1,b)])
    for l in dict.fromkeys([0,D-1,min(D-1,2),*range(D)]):
        for m in MODES:threshold(m,l)

    records=[]
    for i,t in enumerate(grid):
        snap={m:[mat[m][l][i] for l in range(D)] for m in MODES}
        record=classify(snap)
        shield=features2['delta']<=3 and t>=Q(748,1000)
        if shield and record['gap']==YES:raise RuntimeError('low-degree theorem contradiction')
        record.update(theta=str(t),rho=str(t/(50+t)),theta_decimal=float(t),rho_percent=float(100*t/(50+t)),
                      analytic_low_degree_exclusion=shield,
                      **{m+'_by_depth':' '.join(v) for m,v in snap.items()})
        records.append(record)
    baselines={}
    if FIXED in grid:
        j=grid.index(FIXED)
        for label,l in [('wl0',0),('wl1',1),('wl2',2),('stable',D-1)]:
            baselines[label]={m:mat[m][min(l,D-1)][j] for m in MODES}
        for name,vs in [('proxy',proxy(g)),('node_specific_head',tuple(range(len(g))))]:
            baselines[name]={}
            for m in MODES:
                dec=engine.decide(graph_data(g,vs),FIXED,m,cap,limit)
                cert.append(dict(depth=name,**dec));baselines[name][m]=dec['status']
    for i,row in enumerate(records):
        if row['conflict_L2']==YES or grid[i]==FIXED:
            l=min(D-1,2)
            if mat['cont3'][l][i]==NO:row['uniform16']='no'
            else:
                dec=engine.decide(data[l],grid[i],'uniform12',cap,limit)
                row['uniform16']=dec['status']
                cert.append(dict(depth=l,**dec))
        else:row['uniform16']='not_tested'
    return dict(status='complete',structure=features2,stable_depth=D-1,
                class_counts=[m for m,_ in data],points=records,baselines_at_fixed=baselines,
                certificates=cert,grid_gap=tri_or(r['gap'] for r in records),
                grid_recovered=tri_or(r['recovered'] for r in records),
                grid_persistent=tri_or(r['persistent'] for r in records))

def verify_witnesses(g,out):
    parts=views(g)
    for d in out['certificates']:
        if d['status']==YES:
            l=d['depth']
            part=parts[l] if isinstance(l,int) else proxy(g) if l=='proxy' else tuple(range(len(g)))
            if not verify(g,part,Q(d['theta']),d['mode'],d['profiles'],d['cap']):
                raise RuntimeError('invalid physical-row witness')

