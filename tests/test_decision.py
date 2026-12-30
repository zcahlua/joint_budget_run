"""Software-only regression tests, using small fixtures, never a research case."""
import unittest, tempfile, json, zipfile, itertools, math
from fractions import Fraction as Q
from pathlib import Path
import topology, scan, decision as d, run, verify_return

def oracle(g,views,mode,t,cap):
    # Raw Cartesian evaluation independent of solver bounds. Toy fixtures only.
    F=d.costs(mode,t);words=d.domain(mode)
    for sol in itertools.product(words,repeat=max(views)+1):
        if len(set(sol))>cap:continue
        if all(sum((float(F[sol[views[v]][j]-1]-t)*math.sqrt((1+len(nb))/(1+len(g[v]))) for v in nb))<=float(t)+1e-12
               for nb in g for j in range(6)):return 'yes'
    return 'no'

class SolverTests(unittest.TestCase):
    def test_domains(self):
        for mode in ('free4','joint3','joint4'):
            w,b=d.MODES[mode]
            def raw(p,cap):
                if len(p)==6:
                    if sum(i>1 for i in p)<=w:yield tuple(p)
                    return
                for i in range(1,cap+1):yield from raw(p+[i],cap//i)
            allw=set(raw([],1<<b));top=set(d.domain(mode))
            self.assertTrue(top<=allw)
            for word in allw:
                self.assertTrue(any(all(i<=j for i,j in zip(word,prof)) for prof in top))
    def test_rational_and_radicals(self):
        self.assertEqual(d.radical(72),(6,2))
        self.assertEqual(d.interval(Q(-3,2),2,10),(-22,-21))
        self.assertEqual(d.interval(Q(1,3),9,10),(10,10))
        self.assertEqual(d.sign({1:Q(0)}),0)
        self.assertEqual(d.FIXED/(50+d.FIXED),Q(59,4000))
    def test_critical_equality(self):
        with d.Engine() as eng:
            for m in scan.MODES:
                data=d.graph_data([[1],[0]],(0,0))
                self.assertEqual(eng.decide(data,Q(1,2),m,1,400)['status'],'yes')
                self.assertEqual(eng.decide(data,Q(1,2)-Q(1,1000000),m,1,400)['status'],'no')
    def test_raw_rows_and_sharing(self):
        # Two source variables, one joint row; for independence ignore source rows with no unknown edges.
        g=topology.graph(4,[(0,1),(1,2),(2,3)])
        part=(0,0,1,1)
        with d.Engine() as e:
            for m in (*scan.MODES,'joint3'):
                for cap in (1,2):
                    for t in (Q(48,100),Q(61,100)):
                        res=e.decide(d.graph_data(g,part),t,m,cap,50000)
                        self.assertEqual(res['status'],oracle(g,part,m,t,cap))
                        if res['status']=='yes':self.assertTrue(d.verify(g,part,t,m,res['profiles'],cap))
    def test_limits_and_reporting(self):
        g=[[1],[0]]
        with d.Engine() as eng:
            res=eng.decide(d.graph_data(g,(0,1)),Q(1,2), 'free4',2,1)
            self.assertEqual(res['status'],'yes') # all rows vacuous
            path=topology.graph(4,[(0,1),(1,2),(2,3)])
            res=eng.decide(d.graph_data(path,(0,0,1,1)),Q(61,100),'cont3',2,1)
            self.assertEqual(res['status'],'unknown')
        self.assertEqual(scan.first(['no','unknown','yes']),'1..2')
        self.assertEqual(scan.classify(dict(cont3=['yes','yes'],free4=['yes','yes'],joint4=['no','yes']))['recovered'],'yes')
        self.assertEqual(run.counters(['yes','no','unknown'])['upper'],2/3)
    def test_replay_and_pack(self):
        g=topology.graph(3,[(0,1),(1,2)])
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)
            job=('toy','fixture',g,{})
            cfg={'limit':1000,'grid':['1/3','1/2',str(d.FIXED)]}
            self.assertEqual(run.worker(job,cfg,out,False),'complete')
            self.assertEqual(run.worker(job,cfg,out,False),'resumed')
            self.assertEqual(run.worker(job,cfg,out,True),'verified')
            self.assertTrue(run.summarize([job],out,{})['complete'])
            run.save(out/'protocol.json',run.raw(dict(cfg,groups=[])))
            run.save(out/'inventory.json',run.raw({'toy':{'group':'fixture','sha256':topology.digest(g)}}))
            run.pack_results(out)
            self.assertTrue(verify_return.check(out/'RETURN.zip')['status']['complete'])
            with zipfile.ZipFile(out/'RETURN.zip') as z:
                self.assertIn('cases/toy.json.gz',z.namelist())
                self.assertIsNone(z.testzip())
            with self.assertRaises(ValueError):run.worker(job,dict(cfg,limit=1001),out,False)
    def test_parser(self):
        with tempfile.TemporaryDirectory() as t:
            path=Path(t)/'fixture.zip'
            with zipfile.ZipFile(path,'w') as z:
                z.writestr('x/MUTAG_graph_indicator.txt','1\n1\n2\n')
                z.writestr('x/MUTAG_A.txt','1,2\n2,1\n2,2\n')
            self.assertEqual(list(topology.tu_graphs(path,expect=2)),[[[1],[0]],[[]]])
            with self.assertRaises(ValueError):list(topology.tu_graphs(path))
    def test_switches(self):
        g=topology.graph(5,[(0,1),(1,2),(3,4)])
        h,_=topology.rewire(g,42)
        self.assertEqual(list(map(len,g)),list(map(len,h)))
        self.assertEqual(d.views([[],[]]),[(0,0)])
