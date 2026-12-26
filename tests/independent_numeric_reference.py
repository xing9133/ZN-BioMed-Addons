"""Optional developer-only reference tests. Requires NumPy/SciPy and Node, not required by ZN Viewer."""
import json, pathlib, subprocess
import numpy as np
from scipy import ndimage

ROOT=pathlib.Path(__file__).resolve().parents[1]
NODE=r"""
const fs=require('node:fs'),vm=require('node:vm');
const cases=JSON.parse(fs.readFileSync(0,'utf8'));
const results=[];
for(const t of cases){
 const code=fs.readFileSync(t.path,'utf8');
 const run=new vm.Script(code+'\n;run').runInNewContext({});
 const pixels=t.stack?t.pixels.map(c=>c.map(p=>Float64Array.from(p))):t.pixels.map(p=>Float64Array.from(p));
 const o=run({image:t.image,pixels,regions:[],params:t.params});
 results.push(o.tables[0].rows[0]);
}
process.stdout.write(JSON.stringify(results));
"""
rng=np.random.default_rng(726)
cases=[]; expected=[]
def add(name, a, params, ref, stack=False):
    if stack:
        z,h,w=a[0].shape
        image=dict(width=w,height=h,sections=z,pixelSizeUm=[.5,.8],zStepUm=1.5)
        pixels=[[p.ravel().tolist() for p in c] for c in a]
    else:
        h,w=a[0].shape
        image=dict(width=w,height=h,pixelSizeUm=[.5,.8])
        pixels=[c.ravel().tolist() for c in a]
    cases.append(dict(path=str(ROOT/'addons'/name),image=image,pixels=pixels,params=params,stack=stack))
    expected.append(ref)
for _ in range(12):
    a=rng.integers(0,32,(4,7,8)); b=rng.integers(0,32,a.shape)
    m=a>19; k=b>17; both=m&k
    labels,n=ndimage.label(m,structure=ndimage.generate_binary_structure(3,1))
    sizes=np.bincount(labels.ravel())[1:]
    add('zstack-volume.js',[a],dict(ch=0,th=19,bg=3,min=2,edge=False,z=0,extrude=False),{
        2:int(m.sum()),4:float(m.sum()*.6),8:float(a.sum()-3*a.size),10:int((sizes>=2).sum()),11:int(sizes[sizes>=2].sum())
    },True)
    ac=np.maximum(a-3,0); bc=np.maximum(b-2,0)
    add('zstack-colocalization.js',[a,b],dict(a=0,b=1,ta=19,tb=17,ba=3,bb=2,z=0,extrude=False),{
        4:int(both.sum()),7:float(both.sum()*.6),12:float(np.corrcoef(a.ravel(),b.ravel())[0,1]),13:float(ac[both].sum()/ac[m].sum()),14:float(bc[both].sum()/bc[k].sum())
    },True)
    p=rng.integers(0,32,(12,13)); m=p>20
    labels,n=ndimage.label(m,structure=np.ones((3,3),int)); sizes=np.bincount(labels.ravel())[1:]
    add('bodipy-lipid-analysis.js',[p],dict(ch=0,mode='Droplets / 独立脂滴',tm='Fixed raw / 固定原始阈值',th=20,bgm='Typed raw / 输入原始值',bg=2,min=2,max=1000,edge=False,split=False,ceiling=0),{
        2:int(m.sum()),7:float(p.sum()-2*p.size),11:int((sizes>=2).sum()),15:int(n),16:float(sizes.max()/m.sum())
    })
out=json.loads(subprocess.check_output(['node','-e',NODE],input=json.dumps(cases).encode()))
count=0
for c,row,ref in zip(cases,out,expected,strict=True):
    for i,v in ref.items():
        assert np.isclose(row[i],v,rtol=1e-10,atol=1e-10),(c['path'],i,row[i],v)
        count+=1
print(f'PASS {len(cases)} independent NumPy/SciPy reference cases, {count} numerical comparisons (synthetic data only)')
