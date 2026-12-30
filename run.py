#!/usr/bin/env python3
"""Offline-capable CPU runner. All writes go to the chosen output or local data cache."""
import argparse, csv, gzip, hashlib, json, os, platform, subprocess, sys, time
import tempfile, traceback, urllib.request, zipfile, shutil, fcntl
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
from decision import Engine, BASE, views, graph_data, FIXED, verify
from scan import GRID, scan, verify_witnesses, YES, NO, UNK
from topology import cases, digest, URL, tu_graphs

def raw(obj):
    return json.dumps(obj,ensure_ascii=False,separators=(',',':'),sort_keys=True,allow_nan=False).encode('utf-8')

def save(path,body):
    path.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(dir=path.parent,prefix='.partial-')
    try:
        with os.fdopen(fd,'wb') as f:
            f.write(body);f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

def sha(s):return hashlib.sha256(s).hexdigest()

def loadcase(path):
    return json.loads(gzip.decompress(path.read_bytes()))

def files_sig():
    paths=[*BASE.glob('*.py'),BASE/'search.cpp']
    return {p.name:sha(p.read_bytes()) for p in sorted(paths)}

def fetch(path):
    if path.exists():return
    print('Fetching official TU MUTAG archive',flush=True)
    with urllib.request.urlopen(URL,timeout=40) as response:
        if not response.geturl().startswith('https://'): raise ValueError('insecure redirect')
        blob=response.read(16000001)
    if len(blob)>16000000:raise ValueError('oversized MUTAG archive')
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent) as f:
        f.write(blob);f.flush()
        list(tu_graphs(Path(f.name)))
    save(path,blob)

def e0_search(h,cert,engine,limit):
    g=cert['H']['adjacency']
    ps=views(g);D=15*h+3
    # Generic physical-row decisions. Neither cluster IDs nor bipartition given.
    queries=[(0,'free4',NO),(1,'free4',NO),(2,'free4',YES),
             (2,'cont3',YES),(2,'joint4',NO),(D-1,'joint4',NO),
             (D-1,'joint3',NO),(D,'joint3',YES)]
    output=[]
    for L,mode,expected in queries:
        part=ps[min(len(ps)-1,L)]
        d=engine.decide(graph_data(g,part),FIXED,mode,5,limit)
        if d['status'] not in [expected,UNK]:raise RuntimeError('GCN search disagrees at '+str((L,mode)))
        if d['status']==YES and not verify(g,part,FIXED,mode,d['profiles']):raise RuntimeError('physical check')
        output.append(dict(depth=L,**d))
    return output

def compute(job,cfg):
    name,group,g,meta=job
    if group=='E0':
        import e0
        data=e0.run(meta['h'])
        if data['status']!='PASS':raise RuntimeError('E0 failed')
        if meta['h']==1:
            with Engine() as engine:data['direct_search']=e0_search(1,data,engine,cfg['e0_limit'])
        return data
    with Engine() as engine:
        data=scan(g,engine,cfg['limit'],[Q(s) for s in cfg['grid']])
    verify_witnesses(g,data)
    return data

def worker(job,cfg,out,replay):
    name,group,g,meta=job
    key=sha(raw([name,group,digest(g),meta,cfg]))
    path=out/'cases'/(name+'.json.gz')
    if path.exists():
        old=loadcase(path)
        if old['key']!=key or old['payload_sha256']!=sha(raw(old['result'])):
            raise ValueError(name+' stale or damaged result, choose a new --out')
        if not replay:return 'resumed'
    elif replay:raise ValueError('missing case '+name)
    data=json.loads(raw(compute(job,cfg)))
    s=sha(raw(data))
    if replay:
        if old['payload_sha256']!=s:raise ValueError('non-reproducible result '+name)
        return 'verified'
    payload=dict(id=name,group=group,key=key,meta=meta,graph_sha256=digest(g),
                 payload_sha256=s,result=data)
    save(path,gzip.compress(raw(payload),compresslevel=6,mtime=0))
    return 'complete'

def writecsv(path,rows,keys=None):
    import io
    s=io.StringIO()
    columns=keys or list(dict.fromkeys(k for row in rows for k in row))
    if columns:
        w=csv.DictWriter(s,fieldnames=columns);w.writeheader();w.writerows(rows)
    save(path,s.getvalue().encode('utf-8'))

def counters(values):
    n=len(values);t=values.count(YES);u=values.count(UNK)
    return dict(n=n,yes=t,no=values.count(NO),unknown=u,lower=t/n,upper=(t+u)/n)

def summarize(jobs,out,errors):
    points=[];graphs=[];e0rows=[];direct=[];bases=[];intervals=[];seen=defaultdict(list)
    pairs=[];by_id={};done=0
    for name,group,g,meta in jobs:
        path=out/'cases'/(name+'.json.gz')
        if name in errors or not path.exists():continue
        pack=loadcase(path);d=pack['result'];done+=1
        if group=='E0':
            e0rows.append(dict(case=name,**d['checks']))
            for q in d.get('direct_search',[]):
                direct.append(dict(case=name,depth=q['depth'],mode=q['mode'],status=q['status'],
                                   nodes=sum(a['nodes'] for a in q['attempts'])))
            continue
        fields=dict(case=name,group=group)
        for m in ('grid_gap','grid_recovered','grid_persistent'):
            seen[group,'any_grid_point',m].append(d[m])
        g_row=dict(**fields,**d['structure'],stable_depth=d['stable_depth'],grid_gap=d['grid_gap'],
                   grid_recovered=d['grid_recovered'],grid_persistent=d['grid_persistent'],
                   direct_calls=len(d['certificates']),unresolved_calls=sum(c['status']==UNK for c in d['certificates']),
                   ordered_graph_sha256=pack['graph_sha256'],**meta)
        graphs.append(g_row);by_id[name]=g_row
        for r in d['points']:
            points.append(dict(**fields,**r))
            for m in ['gap','recovered','persistent','conflict_L2']:
                seen[group,r['theta'],m].append(r[m])
        # Lower endpoint establishes both individual tests; upper rules out their conjunction.
        for L in range(d['stable_depth']+1):
            span=[pt for pt in d['points'] if
                  pt['cont3_by_depth'].split()[L]==YES and pt['free4_by_depth'].split()[L]==YES
                  and pt['joint4_by_depth'].split()[L]==NO]
            if not span:continue
            lo,hi=span[0],span[-1]
            intervals.append(dict(**fields,L=L,theta_lo=lo['theta'],theta_hi=hi['theta'],
                 rho_lo=lo['rho'],rho_hi=hi['rho'],positive_width=lo['theta']!=hi['theta'],
                 stable_recovery_throughout=lo['joint4_by_depth'].split()[-1]==YES))
        for head,results in d['baselines_at_fixed'].items():bases.append(dict(**fields,head=head,**results))
    for g in graphs:
        p=by_id.get(g.get('parent',''))
        if not p:continue
        pairs.append(dict(parent=p['case'],switched=g['case'],same_degree_sequence=True,
                          gap_original=p['grid_gap'],gap_switched=g['grid_gap'],
                          transitivity_original=p['transitivity'],transitivity_switched=g['transitivity'],
                          view_mass_original=p['same_view_mass_mean'],view_mass_switched=g['same_view_mass_mean']))
    summary=[dict(group=k,theta=t,metric=m,**counters(v)) for (k,t,m),v in sorted(seen.items())]
    for fn,items in [('points',points),('certified_intervals',intervals),('graphs',graphs),('E0',e0rows),('E0_direct',direct),
                     ('baselines',bases),('paired_controls',pairs),('summary',summary)]:
        writecsv(out/(fn+'.csv'),items)
    unresolved=sum(g['unresolved_calls'] for g in graphs)+sum(c['status']==UNK for c in direct)
    status=dict(complete=done==len(jobs) and not errors,finished=done,planned=len(jobs),
                errors=errors,unknown_decisions=unresolved,scope='grid only; unresolved decisions retained')
    save(out/'status.json',raw(status))
    return status

def pack_results(out):
    members=sorted([*out.glob('*.json'),*out.glob('*.csv'),*(out/'cases').glob('*.json.gz')])
    with tempfile.NamedTemporaryFile(dir=out,prefix='.packing-',delete=False) as f:tmp=Path(f.name)
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in members:z.write(p,p.relative_to(out))
        z.writestr('SHA256SUMS',''.join('%s  %s\n'%(sha(p.read_bytes()),p.relative_to(out)) for p in members))
    os.replace(tmp,out/'RETURN.zip')

def run(args,out):
    groups=args.groups.split(',')
    if not set(groups)<={'e0','sparse','community','mutag'} or len(set(groups))!=len(groups):raise ValueError('bad groups')
    errors={};jobs=[]
    if 'e0' in groups:
        jobs.extend(('e0-h%d'%h,'E0',[],{'h':h}) for h in (1,2,4))
    if 'sparse' in groups or 'community' in groups:
        jobs.extend(cases(set(groups)-{'mutag'},args.seed,args.replicates))
    if 'mutag' in groups:
        try:
            if args.fetch_mutag:fetch(args.mutag)
            jobs.extend(list(cases(['mutag'],args.seed,args.replicates,args.mutag)))
        except Exception as e:
            errors['MUTAG']=str(e)
            print('MUTAG unavailable. Other groups will proceed. Use --mutag PATH and resume:',e,flush=True)
    grid=sorted(set(Q(v) for v in args.theta.split(','))) if args.theta else GRID
    if not grid or any(not 0<t<1 for t in grid):raise ValueError('theta outside (0,1)')
    cfg=dict(schema=1,files=files_sig(),seed=args.seed,replicates=args.replicates,
             limit=args.limit,e0_limit=args.e0_limit,grid=list(map(str,grid)),groups=sorted(groups))
    plan=out/'protocol.json'
    if plan.exists() and json.loads(plan.read_bytes())!=cfg:raise ValueError('protocol changed; choose fresh --out')
    old=out/'inventory.json'
    inventory={name:{'group':group,'meta':meta,'sha256':digest(g)} for name,group,g,meta in jobs}
    if old.exists() and any(inventory.get(k)!=v for k,v in json.loads(old.read_bytes()).items()):
        raise ValueError('missing or changed input; restore original data or choose fresh --out')
    if args.replay:
        if errors or not old.exists() or inventory!=json.loads(old.read_bytes()):
            raise ValueError('cannot replay without the original inventory and inputs')
    if not args.replay:
        save(plan,raw(cfg));save(old,raw(inventory))
        save(out/'platform.json',raw(dict(os=platform.system(),cpu=platform.machine(),python=sys.version,
             compiler=(BASE/'build'/'compiler.txt').read_text() if (BASE/'build'/'compiler.txt').exists() else 'provided')))
    print('Scheduled',len(jobs),'cases in',out,'workers',args.workers,flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        active={pool.submit(worker,j,cfg,out,args.replay):j[0] for j in jobs}
        for i,future in enumerate(as_completed(active),1):
            name=active[future]
            try:tag=future.result()
            except Exception as e:
                traceback.print_exc()
                errors[name]=str(e);tag='ERROR'
            print('%d/%d %s %s'%(i,len(jobs),name,tag),flush=True)
    if args.replay:
        if errors:raise RuntimeError(errors)
        print('All individual certificates reproduced.')
        return 0
    status=summarize(jobs,out,errors)
    pack_results(out)
    print(json.dumps(status,indent=2),flush=True)
    print('Return archive:',out/'RETURN.zip')
    return 0 if status['complete'] else 2

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--groups',default='e0,sparse,community,mutag')
    p.add_argument('--mutag',type=Path,default=BASE/'data'/'MUTAG.zip')
    p.add_argument('--fetch-mutag',action='store_true')
    p.add_argument('--out',type=Path,default=BASE/'out')
    p.add_argument('--seed',type=int,default=20261231)
    p.add_argument('--replicates',type=int,default=10)
    p.add_argument('--workers',type=int,default=min(os.cpu_count() or 1,4))
    p.add_argument('--limit',type=int,default=20000,help='DFS nodes per E1 decision per enclosure')
    p.add_argument('--e0-limit',type=int,default=200000,help='DFS nodes per H1 cross-check')
    p.add_argument('--theta',default='',help='optional comma separated rational list')
    p.add_argument('--replay',action='store_true')
    args=p.parse_args()
    if min(args.workers,args.replicates,args.limit,args.e0_limit)<1 or args.replicates>999:
        p.error('positive limits and 1..999 replicates required')
    out=args.out.resolve()
    if out==BASE or out==Path('/'):p.error('use a dedicated output folder')
    out.mkdir(parents=True,exist_ok=True)
    if not (out/'protocol.json').exists() and any(q.name!='.lock' for q in out.iterdir()):
        p.error('unrecognized nonempty output directory')
    with open(out/'.lock','a') as fp:
        fcntl.flock(fp,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return run(args,out)
if __name__=='__main__':sys.exit(main())

