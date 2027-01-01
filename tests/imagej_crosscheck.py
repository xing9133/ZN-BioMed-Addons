"""Execute ImageJ 1.54p itself against ZN add-ons, not a reimplementation.
Real public fluorescence sample is an arithmetic proxy, not marker-specific truth.
Requires Java 17+ JDK, pinned ij.jar, Node, NumPy, Pillow.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from PIL import Image
from stage83_regression import run
ROOT=Path(__file__).resolve().parents[1]
JAR_SHA="2e1a09961dfb41cee66ddc821b2577a41a072566ce45a49bae69267099741e20"
SAMPLE_SHA="f5ddbfc9556b169355c55807db4804c780d547c91ba40ba6ddb4969842e330ea"

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def ref(jar,a,b,ta,tb,bg,um,tmp):
    p,q=tmp/'a.tif',tmp/'b.tif'
    Image.fromarray(a).save(p);Image.fromarray(b).save(q)
    cmd=['java','-Djava.awt.headless=true','-cp',str(jar),str(ROOT/'tests/ImageJReference.java'),str(p),str(q),str(ta),str(tb),str(bg),*map(str,um)]
    out=subprocess.check_output(cmd,text=True,timeout=60)
    vals=dict(x.split('=',1) for x in out.splitlines() if '=' in x)
    assert vals.pop('version')=='1.54p'
    masks=[np.asarray(Image.open(str(f)+suffix)).copy() for f,suffix in [(p,'.mask.tif'),(q,'.mask.tif'),(p,'.intersection.tif')]]
    return {k:float(v) for k,v in vals.items()},masks

def compare(a,b,ta,tb,bg,um,jar,tmp,label):
    j,masks=ref(jar,a,b,ta,tb,bg,um,tmp)
    checks=0
    def eq(x,y,metric):
        nonlocal checks
        checks+=1
        if y is None or (isinstance(y,float) and math.isnan(y)):assert x is None,(label,metric,x,y)
        else:assert x is not None and math.isclose(x,y,rel_tol=1e-9,abs_tol=1e-7),(label,metric,x,y)
    def mask_eq(x,y):
        nonlocal checks
        assert np.array_equal(np.asarray(x).reshape(y.shape),y),label
        checks+=1
    def frac(x,y):return 100*x/y if y else None
    for plugin in ('iba1-cd68.js','iba1-abeta.js'):
        o=run(plugin,[a,b],dict(a=0,b=1,ta=ta,tb=tb,bg=bg,radius=2),um=um)
        r=o['tables'][0]['rows'][0]
        expected=[j['n'],j['a'],j['b'],j['c'],frac(j['b'],j['n']),frac(j['c'],j['a']),frac(j['c'],j['b']),j['target_mean_in_a'],j['target_integral_in_a'],j['target_integral_intersection'],j['area_a'],j['area_b'],j['area_c']]
        for i,v in enumerate(expected,1):eq(r[i],v,plugin+':'+str(i))
        assert len(o['masks'])==3
        for v,m in zip(o['masks'],masks):mask_eq(v,m)
        if plugin=='iba1-abeta.js':eq(len(o['tables'][2]['rows']),j['particles_b'],'plaque candidates')
    # Lipid-load mode: intensity, burden and threshold masks. Count (no split, no filters)
    # is checked separately in droplet mode; neither name implies real lipid identity.
    for mode in ('Lipid load / 脂质负荷','Droplets / 独立脂滴'):
        o=run('bodipy-lipid-analysis.js',[a],dict(ch=0,mode=mode,tm='Fixed raw / 固定原始阈值',th=ta,bgm='Typed raw / 输入原始值',bg=bg,min=1,max=a.size,edge=False,split=False,ceiling=0),um=um)
        r=o['tables'][0]['rows'][0]
        v=j['positive_mean_a'];k=j['a']
        expected={1:j['n'],2:k,3:frac(k,j['n']),4:j['area_a'],5:j['mean_a'],6:j['mean_a']-bg,7:j['n']*(j['mean_a']-bg),8:v,9:v-bg,10:k*(v-bg) if k else 0,11:j['particles_a'] if mode.startswith('Droplets') else None,15:j['particles_a']}
        for i,e in expected.items():eq(r[i],e,mode+':'+str(i))
        mask_eq(o['masks'][0],masks[0])
    # With all red components retained, classified plus ambiguous objects must
    # equal ImageJ Analyze Particles red count. Classification itself is not
    # cross-validated by this total.
    o=run('tandem-lc3.js',[a,b],dict(r=0,g=1,rt=ta,gt=tb,min=1,max=a.size,overlap=.5,split=False,sep=4),um=um)
    r=o['tables'][0]['rows'][0]
    eq(sum(r[1:4]),j['particles_a'],'LC3 total candidates');eq(r[4],0,'LC3 rejected')
    union=np.maximum.reduce([np.asarray(m) for m in o['masks']])
    mask_eq(union,masks[0])
    print(json.dumps(dict(case=label,checks=checks,positive_a=int(j['a']),positive_b=int(j['b']),overlap=int(j['c']),particles_a=int(j['particles_a']),particles_b=int(j['particles_b']))))
    return checks

def cell_geometry(jar,tmp):
    # Independent hand-defined compartments, not masks inferred from the plugin.
    n=np.zeros((11,13),np.uint16);c=n.copy();sig=n.copy()
    n[5,6]=100;c[4:7,5:8]=100;sig[c>0]=20;sig[n>0]=50
    cyt=((c>0)&(n==0)).astype(np.uint16)*100
    jn,_=ref(jar,n,sig,50,0,2,(.5,.8),tmp)
    jc,_=ref(jar,cyt,sig,50,0,2,(.5,.8),tmp)
    o=run('nuclear-cytoplasmic-precision.js',[n,c,sig],dict(nuc=0,cell=1,sig=2,nt=50,ct=50,min=1,bg=2,edge=True,split=False,sep=4))
    row=o['tables'][1]['rows'][0]
    expect=[jn['a'],jc['a'],jn['target_mean_in_a'],jc['target_mean_in_a'],jn['target_mean_in_a']/jc['target_mean_in_a']]
    for a,b in zip(row[2:7],expect):assert math.isclose(a,b,abs_tol=1e-9)
    for a,b in zip(o['masks'],[n>0,cyt>0]):
        assert np.array_equal(np.asarray(a).reshape(n.shape),b.astype(np.uint8)*255)
    print('PASS N/C synthetic compartment ROI: 7 checks')
    # Simple interior line: comparison of thinning masks only, not branch/Sholl equivalence.
    a=np.zeros((12,13),np.uint16);a[6,3:10]=100
    ref(jar,a,a,50,50,0,(.5,.8),tmp)
    with Image.open(str(tmp/'a.tif')+'.skeleton.tif') as im:sk=np.asarray(im).copy()
    o=run('microglia-morphology.js',[a],dict(ch=0,th=50,step=1,center='Foreground centroid proxy / 前景质心'),um=(.5,.8))
    assert np.array_equal(np.asarray(o['masks'][1]).reshape(a.shape),sk)
    print('PASS morphology synthetic straight-line ImageJ skeleton: 1 check')
    return 8

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jar',type=Path,required=True);p.add_argument('--sample',type=Path,required=True)
    a=p.parse_args();assert sha(a.jar)==JAR_SHA;assert sha(a.sample)==SAMPLE_SHA
    with Image.open(a.sample) as im:
        assert im.n_frames==3 and im.mode=='P'
        im.seek(0);x=np.asarray(im).copy();im.seek(1);y=np.asarray(im).copy()
    total=0
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        total+=compare(x,y,100,100,5,(.5,.8),a.jar,tmp,'public-fluorescent-cells-raw-planes-proxy')
        u=np.zeros((16,19),np.uint16);v=u.copy()
        u[2:5,2:5]=500;u[5,5]=500;u[9:13,12:16]=600;u[10,13]=0;u[0,0]=255;v[3:6,3:6]=900;v[9:11,12:15]=800
        total+=compare(u,v,255,500,10,(.5,2),a.jar,tmp,'synthetic-16bit-diagonal-hole-threshold-tie')
        total+=compare(np.zeros_like(u),v,255,500,10,(.5,2),a.jar,tmp,'synthetic-empty-A')
        total+=compare(u,np.zeros_like(v),255,500,10,(.5,2),a.jar,tmp,'synthetic-empty-B')
        total+=cell_geometry(a.jar,tmp)
    print(f'PASS ImageJ 1.54p: {total} checks; 1 real public fluorescence proxy, 5 synthetic cases')
if __name__=='__main__':main()
