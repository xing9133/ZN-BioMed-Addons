"""Independent real dual-channel overlap benchmark. Requires numpy, scipy, Pillow, Node.
Use original registered grayscale planes, not RGB composites. No biological ground truth inferred.
"""
import argparse,json,subprocess
from pathlib import Path
import numpy as np
from scipy import ndimage
from real_image_validation import load_image,annotation_scores
ROOT=Path(__file__).resolve().parents[1]
NODE=r"""
const fs=require('fs'),vm=require('vm'),p=JSON.parse(fs.readFileSync(0,'utf8'));
const c=vm.createContext({p});vm.runInContext(fs.readFileSync(p.path,'utf8'),c);
const o=vm.runInContext('run({image:{width:p.w,height:p.h,pixelSizeUm:p.um},pixels:p.planes.map(x=>Float64Array.from(x)),regions:[],params:p.params})',c);
process.stdout.write(JSON.stringify({tables:o.tables, masks:o.images.slice(1,4).map(x=>Array.from(x.data).filter((_,i)=>i%3===0))}));
"""
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["cd68","abeta"])
    p.add_argument("iba1",type=Path);p.add_argument("target",type=Path)
    for k in ["ta","tb","bg"]:p.add_argument("--"+k,type=float,required=True)
    p.add_argument("--um",type=float,nargs=2,required=True)
    p.add_argument("--radius",type=float,default=10)
    p.add_argument("--annotation",type=Path,nargs=3,help="Independent IBA1, target, intersection masks")
    a=p.parse_args()
    A,B=map(load_image,[a.iba1,a.target])
    if A.ndim!=2 or B.shape!=A.shape:raise ValueError("Registered equal-size grayscale planes required")
    if not all(np.isfinite(x) and x>=0 for x in [a.ta,a.tb,a.bg]) or not all(np.isfinite(x) and x>0 for x in [*a.um,a.radius]):raise ValueError("Invalid parameters")
    h,w=A.shape
    req=dict(path=str(ROOT/"addons"/("iba1-"+a.mode+".js")),w=w,h=h,um=a.um,planes=[A.ravel().tolist(),B.ravel().tolist()],params=dict(a=0,b=1,ta=a.ta,tb=a.tb,bg=a.bg,radius=a.radius))
    o=json.loads(subprocess.check_output(["node","-e",NODE],input=json.dumps(req).encode(),timeout=90))
    X,Y=A>a.ta,B>a.tb;Z=X&Y;N=A.size;x,y,z=map(np.count_nonzero,[X,Y,Z]);C=B.astype(float)-a.bg
    expected=[N,x,y,z,100*y/N,100*z/x if x else None,100*z/y if y else None,C[X].mean() if x else None,C[X].sum(),C[Z].sum(),x*np.prod(a.um),y*np.prod(a.um),z*np.prod(a.um)]
    def verify(actual,expected):
        assert len(actual)==len(expected)
        for u,v in zip(actual,expected):
            assert (u is None if v is None else u is not None and np.isclose(u,v,rtol=1e-9,atol=1e-8)),(u,v)
    verify(o["tables"][0]["rows"][0][1:],expected)
    assert len(o["masks"])==3
    for m,t in zip(o["masks"],[X,Y,Z]):assert np.array_equal(np.asarray(m).reshape(h,w),t.astype(np.uint8)*255)
    checks=16
    if a.mode=="abeta":
        d=ndimage.distance_transform_edt(~Y,sampling=a.um[::-1]) if y else np.full(A.shape,np.inf)
        bands=[d==0,(d>0)&(d<=a.radius),(d>a.radius)&(d<=2*a.radius),(d>2*a.radius)&np.isfinite(d),~np.isfinite(d)]
        assert len(o["tables"][1]["rows"])==5
        for row,m in zip(o["tables"][1]["rows"],bands):
            n=int(m.sum());k=int((m&X).sum());verify(row[2:],[n,k,100*k/n if n else None,a.radius]);checks+=4
        lab,n=ndimage.label(Y,structure=np.ones((3,3)))
        assert sorted(r[2] for r in o["tables"][2]["rows"])==sorted(np.bincount(lab.ravel())[1:].tolist());checks+=1
    result=dict(arithmetic="PASS",checks=checks,biological_accuracy="not established")
    if a.annotation:result["annotation"]=[annotation_scores(m,load_image(f)) for m,f in zip([X,Y,Z],a.annotation)]
    print(json.dumps(result,indent=2,allow_nan=False))
if __name__=="__main__":main()

