#!/usr/bin/env python3
"""Check an E0/E1 return bundle in place, without unpacking it or executing a solver."""
import argparse,csv,gzip,hashlib,io,json,sys,zipfile
from collections import Counter
from pathlib import PurePosixPath

def check(path):
    def require(cond,msg):
        if not cond:raise ValueError(msg)
    with zipfile.ZipFile(path) as z:
        names=z.namelist()
        require(len(names)==len(set(names)) and len(names)<=50000,'duplicate or excess files')
        require(all(not PurePosixPath(n).is_absolute() and '..' not in PurePosixPath(n).parts for n in names),'invalid paths')
        require(all(x.file_size<=100000000 for x in z.infolist()),'excess size')
        manifest=dict()
        for line in z.read('SHA256SUMS').decode().splitlines():
            h,n=line.split('  ',1)
            require(n not in manifest,'duplicate hash')
            manifest[n]=h
        require(set(manifest)==set(names)-{'SHA256SUMS'},'member list mismatch')
        for n,h in manifest.items():
            require(hashlib.sha256(z.read(n)).hexdigest()==h,'hash mismatch '+n)
        inventory=json.loads(z.read('inventory.json'))
        protocol=json.loads(z.read('protocol.json'))
        status=json.loads(z.read('status.json'))
        require(len(inventory)==status['planned'],'wrong inventory count')
        allcases={k[6:-8] for k in names if k.startswith('cases/') and k.endswith('.json.gz')}
        require(allcases<=set(inventory),'unlisted case')
        counted=Counter()
        for k in allcases:
            with gzip.GzipFile(fileobj=io.BytesIO(z.read('cases/'+k+'.json.gz'))) as f:
                data=f.read(100000001)
            require(len(data)<=100000000,'case too large')
            obj=json.loads(data)
            d=obj['result']
            require(obj['id']==k and obj['group']==inventory[k]['group'] and
                    obj['graph_sha256']==inventory[k]['sha256'],'case mismatch '+k)
            require(obj['payload_sha256']==hashlib.sha256(json.dumps(d,ensure_ascii=False,
                    separators=(',',':'),sort_keys=True,allow_nan=False).encode()).hexdigest(),'payload mismatch '+k)
            require(d['status']==('PASS' if obj['group']=='E0' else 'complete'),'bad case status')
            if obj['group']!='E0':
                require([a['theta'] for a in d['points']]==protocol['grid'],'grid mismatch')
            counted[obj['group']]+=1
        if status['complete']:
            require(not status['errors'] and allcases==set(inventory) and
                    status['finished']==status['planned'],'missing completed cases')
            require('mutag' not in protocol['groups'] or counted['mutag']==188,'MUTAG missing')
            require('e0' not in protocol['groups'] or counted['E0']==3,'E0 missing')
            require('sparse' not in protocol['groups'] or counted['sparse']==20,'sparse controls missing')
            if 'community' in protocol['groups']:
                require(counted['sbm']==counted['sbm_switch']==6*protocol['replicates']
                        and counted['chain']==counted['chain_switch']==9,'community controls missing')
        return dict(status=status,groups=dict(counted),grid_size=len(protocol['grid']))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('archive',nargs='?',default='out/RETURN.zip')
    report=check(p.parse_args().archive)
    print(json.dumps(report,indent=2,ensure_ascii=False))
    sys.exit(0 if report['status']['complete'] else 2)
