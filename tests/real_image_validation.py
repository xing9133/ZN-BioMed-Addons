"""Optional real-image arithmetic benchmark; never infers biological ground truth.
Requires Python NumPy, SciPy, Pillow and Node. Images remain on the local machine.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image
from scipy import ndimage, optimize

ROOT = Path(__file__).resolve().parents[1]
NODE = r"""
const fs=require('node:fs'),vm=require('node:vm'),p=JSON.parse(fs.readFileSync(0,'utf8'));
const src=fs.readFileSync(p.path,'utf8'),ctx=vm.createContext({p});
vm.runInContext(src,ctx);
const out=vm.runInContext(`run({image:{width:p.width,height:p.height,pixelSizeUm:null,
 channels:p.pixels.map((_,i)=>({name:String(i)}))},pixels:p.pixels.map(a=>Float64Array.from(a)),
 regions:[],params:{...Object.fromEntries(JSON.parse(p.header).inputs.map(x=>[x.key,x.default])),...p.params}})`,ctx);
const m=out.images.find(x=>x.name.includes('binary positive mask')||x.name.includes('Binary positive mask'));
if(!m)throw Error('Missing binary mask');
if(m.width!==p.width||m.height!==p.height||m.data.length!==3*p.width*p.height)throw Error('Invalid mask dimensions');
const mask=[];for(let i=0;i<m.data.length;i+=3){
 if(![0,255].includes(m.data[i])||m.data[i]!==m.data[i+1]||m.data[i]!==m.data[i+2])throw Error('Nonbinary mask');
 mask.push(m.data[i]===255?1:0);
}
process.stdout.write(JSON.stringify({summary:Object.fromEntries(out.tables[0].columns.map((c,i)=>[c,out.tables[0].rows[0][i]])),mask}));
"""

def load_image(path):
    with Image.open(path) as im:
        if getattr(im, "n_frames", 1) != 1:
            raise ValueError("Supply one unambiguous 2D section, not a multipage TIFF")
        if im.mode not in ("L", "I", "F", "I;16", "I;16L", "I;16B", "RGB"):
            raise ValueError(f"Unsupported mode {im.mode}; no implicit conversion")
        a = np.array(im)
    if not np.isfinite(a).all() or np.any(a < 0):
        raise ValueError("Image must contain finite nonnegative pixels")
    return a

def run_plugin(filename, a, params):
    if a.ndim == 2:
        a = a[..., None]
    h, w, _ = a.shape
    path = ROOT / "addons" / filename
    header = path.read_text().split("ZN-ADDON", 1)[1].split("*/", 1)[0]
    req = dict(path=str(path), header=header, width=w, height=h,
               pixels=[c.ravel().tolist() for c in np.moveaxis(a, -1, 0)], params=params)
    out = json.loads(subprocess.check_output(["node", "-e", NODE], input=json.dumps(req).encode(), timeout=90))
    return out["summary"], np.array(out["mask"], bool).reshape(h, w)

def verify(row, expected, actual_mask, expected_mask):
    for name, value in expected.items():
        if np.isnan(value):
            assert row[name] is None, (name, row[name], value)
        else:
            assert row[name] is not None and np.isclose(row[name], value, rtol=1e-9, atol=1e-8), (name, row[name], value)
    assert np.array_equal(actual_mask, expected_mask), "Pixelwise mask mismatch"
    return len(expected) + 1

def annotation_scores(pred, truth):
    if truth.shape != pred.shape or not np.isin(truth, [0, 1, 255]).all():
        raise ValueError("Annotation must be a same-size 2D 0/1 or 0/255 mask; no resizing")
    truth = truth > 0
    tp = int((pred & truth).sum()); fp = int((pred & ~truth).sum()); fn = int((~pred & truth).sum())
    union = tp + fp + fn
    return dict(tp=tp, fp=fp, fn=fn, dice=2*tp/(2*tp+fp+fn) if union else None,
                iou=tp/union if union else None,
                precision=tp/(tp+fp) if tp+fp else None, recall=tp/(tp+fn) if tp+fn else None)

def bodipy(a, args):
    if a.ndim == 3:
        if not args.allow_rgb_preview or args.channel is None:
            raise ValueError("RGB fluorescence is display-only; explicitly provide --allow-rgb-preview --channel 0/1/2")
        if not 0 <= args.channel < a.shape[2]:
            raise ValueError("Invalid RGB channel")
        a = a[..., args.channel]
    elif args.channel is not None:
        raise ValueError("Do not select a channel from grayscale input")
    a = a.astype(float)
    if args.threshold is None or args.background is None:
        raise ValueError("BODIPY requires explicit --threshold and --background")
    params = dict(ch=0, mode="Droplets / 独立脂滴", tm="Fixed raw / 固定原始阈值",
                  th=args.threshold, bgm="Typed raw / 输入原始值", bg=args.background,
                  min=3, max=a.size, edge=False, split=False, ceiling=0)
    row, pred = run_plugin("bodipy-lipid-analysis.js", a, params)
    m = a > args.threshold
    labels, n = ndimage.label(m, structure=np.ones((3, 3), int))
    sizes = np.bincount(labels.ravel())[1:]
    k = int(m.sum()); bg = args.background
    expected = dict(ROI_area_px2=a.size, positive_area_px2=k, positive_area_percent=100*k/a.size,
                    field_MFI_raw=a.mean(), field_MFI_bg_corrected=a.mean()-bg,
                    field_integrated_bg_corrected=a.sum()-a.size*bg,
                    positive_MFI_raw=a[m].mean() if k else np.nan,
                    positive_MFI_bg_corrected=a[m].mean()-bg if k else np.nan,
                    positive_integrated_bg_corrected=a[m].sum()-k*bg,
                    connected_region_candidates=int((sizes >= 3).sum()), raw_connected_regions=n,
                    largest_region_fraction_positive=sizes.max()/k if k else np.nan)
    checks = verify(row, expected, pred, m)
    # The same positive area and corrected MFI must hold when object counting is disabled.
    load, mask = run_plugin("bodipy-lipid-analysis.js", a, {**params,"mode":"Lipid load / 脂质负荷"})
    checks += verify(load, {k:v for k,v in expected.items() if k!="connected_region_candidates"}, mask, m)
    assert load["connected_region_candidates"] is None
    return row, pred, checks + 1

def ihc(a, args):
    if a.ndim != 3 or a.shape[-1] != 3:
        raise ValueError("IHC requires native RGB brightfield image")
    if a.dtype != np.uint8:
        raise ValueError("IHC benchmark defaults use 8-bit white reference 255")
    pos = args.threshold if args.threshold is not None else .2
    params = dict(pos=pos)
    row, pred = run_plugin("ihc-dab-area.js", a, params)
    # Independent general-purpose SciPy NNLS (not the add-on's two-axis calculation).
    mat = np.array([[.65111,.26917],[.70119,.56824],[.29049,.77759]])
    mat /= np.linalg.norm(mat, axis=0)
    od = -np.log(np.maximum(a.astype(float),1)/255)
    unique, inverse = np.unique(a.reshape(-1,3),axis=0,return_inverse=True)
    inverse=inverse.ravel()
    coeff = np.array([optimize.nnls(mat, -np.log(np.maximum(rgb.astype(float),1)/255))[0] for rgb in unique])
    dab = coeff[inverse,1].reshape(a.shape[:2])
    residual = np.linalg.norm(od-(coeff[inverse]@mat.T).reshape(a.shape),axis=-1)
    tissue = od.mean(axis=-1)>=.06
    m = tissue & (dab>=pos); t=int(tissue.sum()); k=int(m.sum()); n=tissue.size
    expected = dict(ROI_px=n,tissue_px=t,tissue_percent_ROI=100*t/n,DAB_positive_px=k,
                    DAB_area_percent_tissue=100*k/t if t else np.nan,
                    tissue_mean_DAB_OD=dab[tissue].mean() if t else np.nan,
                    positive_mean_DAB_OD=dab[m].mean() if k else np.nan,
                    whole_tissue_DAB_IOD_OD_px=dab[tissue].sum(),positive_DAB_IOD_OD_px=dab[m].sum(),
                    mean_fit_residual_OD=residual[tissue].mean() if t else np.nan,
                    high_residual_percent_tissue=100*(residual[tissue]>.2).sum()/t if t else np.nan,
                    floor_percent_ROI=100*(a<=1).any(-1).sum()/n,above_white_percent_ROI=0)
    return row, pred, verify(row, expected, pred, m)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["bodipy","ihc"]);p.add_argument("image",type=Path)
    p.add_argument("--threshold",type=float);p.add_argument("--background",type=float)
    p.add_argument("--channel",type=int);p.add_argument("--allow-rgb-preview",action="store_true")
    p.add_argument("--annotation",type=Path,help="Optional independently drawn binary mask in same coordinates")
    p.add_argument("--mask-out",type=Path,help="Optional new PNG export (no overwrite)")
    args=p.parse_args()
    for val in [args.threshold,args.background]:
        if val is not None and (not np.isfinite(val) or val<0):
            p.error("Threshold and background must be finite nonnegative values")
    a=load_image(args.image)
    row, mask, checks=(bodipy if args.mode=="bodipy" else ihc)(a,args)
    result=dict(mode=args.mode,image_sha256=hashlib.sha256(args.image.read_bytes()).hexdigest(),
                shape=list(a.shape),dtype=str(a.dtype),checks=checks,arithmetic="PASS",
                evidence="RGB fluorescence preview only" if args.mode=="bodipy" and a.ndim==3 else "real image arithmetic only",
                params=dict(threshold=args.threshold,background=args.background,channel=args.channel),
                summary=row,annotation=None)
    if args.annotation:
        result["annotation"]=annotation_scores(mask,load_image(args.annotation))
    if args.mask_out:
        with args.mask_out.open("xb") as fh:
            Image.fromarray(mask.astype(np.uint8)*255).save(fh,format="PNG")
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=="__main__":
    main()
