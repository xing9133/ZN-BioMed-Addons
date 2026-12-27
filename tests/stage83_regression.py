"""Independent synthetic regression of overlap, nuclear/cytoplasm, LC3 and morphology.
Not real microscopy or biological segmentation ground truth. Run with Python + Node.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from PIL import Image
from scipy import ndimage
ROOT=Path(__file__).resolve().parents[1]
NODE=r"""
const fs=require('fs'),vm=require('vm'),p=JSON.parse(fs.readFileSync(0,'utf8'));
const c=vm.createContext({p});vm.runInContext(fs.readFileSync(p.path,'utf8'),c);
const o=vm.runInContext('run({image:{width:p.w,height:p.h,pixelSizeUm:p.um},pixels:p.planes.map(x=>Float64Array.from(x)),regions:p.regions,params:p.params})',c);
process.stdout.write(JSON.stringify({tables:o.tables,masks:o.images.slice(1).map(m=>Array.from(m.data).filter((_,i)=>i%3===0))}));
"""
def run(file,planes,params,um=(.5,2),regions=()):
    h,w=planes[0].shape
    p=dict(path=str(ROOT/'addons'/file),w=w,h=h,um=um,planes=[x.ravel().tolist() for x in planes],regions=list(regions),params=params)
    return json.loads(subprocess.check_output(['node','-e',NODE],input=json.dumps(p).encode(),timeout=30))
def equal(a,b):
    assert (a is None if b is None else a is not None and np.isclose(a,b)),(a,b)
def mask(actual,expected):
    assert np.array_equal(np.asarray(actual).reshape(expected.shape),expected.astype(np.uint8)*255)
def overlap():
    rng=np.random.default_rng(83); checks=0
    with tempfile.TemporaryDirectory() as td:
        a,b=Path(td)/'a.tif',Path(td)/'b.tif'
        for kind in ('random','empty-target','empty-iba1','threshold-ties'):
            A=rng.integers(0,32,(13,17),dtype=np.uint16);B=rng.integers(0,32,A.shape,dtype=np.uint16)
            if kind=='empty-target':B[:]=0
            if kind=='empty-iba1':A[:]=0
            if kind=='threshold-ties':A[::2]=15;B[:,::2]=15
            Image.fromarray(A).save(a);Image.fromarray(B).save(b)
            for mode in ('cd68','abeta'):
                out=subprocess.check_output([sys.executable,str(ROOT/'tests/overlap_real_validation.py'),mode,str(a),str(b),'--ta','15','--tb','15','--bg','2','--um','.5','2','--radius','2'],text=True)
                checks+=json.loads(out)['checks']
    print(f'PASS overlap CLI 8 synthetic TIFF cases, {checks} independent comparisons')
def lc3():
    rng=np.random.default_rng(84);checks=0
    for _ in range(12):
        R=rng.integers(0,20,(15,21));G=rng.integers(0,20,R.shape)
        labs,n=ndimage.label(R>14,structure=np.ones((3,3)))
        expected=[np.zeros(R.shape,bool) for _ in range(3)];counts=[0,0,0,0]
        for j in range(1,n+1):
            x=labs==j;area=int(x.sum())
            if not 2<=area<=10:counts[3]+=1;continue
            f=(x&(G>10)).sum()/area;k=0 if f>=.5 else 1 if f==0 else 2
            counts[k]+=1;expected[k]|=x
        o=run('tandem-lc3.js',[R,G],dict(r=0,g=1,rt=14,gt=10,min=2,max=10,overlap=.5,split=False,sep=4))
        assert o['tables'][0]['rows'][0][1:5]==counts
        assert len(o['masks'])==3
        for a,b in zip(o['masks'],expected):mask(a,b)
        equal(o['tables'][0]['rows'][0][5],counts[1]/sum(counts[:2]) if sum(counts[:2]) else None)
        checks+=8
    print(f'PASS LC3 12 independent connected-component cases, {checks} comparisons')
def nc():
    rng=np.random.default_rng(85);checks=0
    for _ in range(12):
        N=np.zeros((12,16),int);C=N.copy()
        for y,x in [(2,2),(7,10)]:
            N[y+1,x+1]=20;C[y:y+3,x:x+3]=20
        C[0,15]=20
        S=rng.integers(5,40,N.shape)
        o=run('nuclear-cytoplasmic-precision.js',[N,C,S],dict(nuc=0,cell=1,sig=2,nt=10,ct=10,min=1,bg=2,edge=True,split=False,sep=4))
        lab,n=ndimage.label(C>10);accepted_n=np.zeros(N.shape,bool);accepted_c=accepted_n.copy();rows=[]
        for j in range(1,n+1):
            cell=lab==j;nuc=cell&(N>10);cyt=cell&~nuc
            if not nuc.any():continue
            nm=S[nuc].mean()-2;cm=S[cyt].mean()-2
            rows.append([nuc.sum(),cyt.sum(),nm,cm,nm/cm]);accepted_n|=nuc;accepted_c|=cyt
        for a,b in zip(o['tables'][1]['rows'],rows):
            for u,v in zip(a[2:7],b):equal(u,v);checks+=1
        assert len(o['tables'][1]['rows'])==2
        assert o['tables'][0]['rows'][0][1:3]==[2,2]
        equal(o['tables'][0]['rows'][0][4],1)
        mask(o['masks'][0],accepted_n);mask(o['masks'][1],accepted_c);checks+=5
    print(f'PASS N/C 12 independent isolated two-cell cases, {checks} comparisons')
def morphology():
    cases=[([(2,i) for i in range(1,6)],2,2.,1,'no'),
           ([(i,i) for i in range(1,6)],2,4*np.hypot(.5,2),1,'no'),
           ([(0,0),(0,1),(5,5)],2,.5,2,'yes')]
    for pts,ends,length,n,edge in cases:
        a=np.zeros((8,8),int)
        for y,x in pts:a[y,x]=20
        o=run('microglia-morphology.js',[a],dict(ch=0,th=10,step=1,center='Foreground centroid proxy / 前景质心'))
        r=o['tables'][0]['rows'][0]
        for u,v in [(r[1],len(pts)),(r[4],ends),(r[6],length),(r[14],n)]:equal(u,v)
        assert r[15]==edge
        mask(o['masks'][0],a>10);mask(o['masks'][1],a>10)
    print('PASS morphology 3 analytic graph cases, 21 comparisons')
if __name__=='__main__':
    overlap();lc3();nc();morphology()
