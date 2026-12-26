/* ZN-ADDON
{
  "id": "biomed-he-tissue-nuclei",
  "name": "HE组织及核候选 / H&E tissue and nuclear candidates",
  "version": "0.1.0",
  "api": 1,
  "purpose": "H&E stain fractions and hematoxylin nuclear candidates / HE染色与核候选",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Ruifrok & Johnston. Anal Quant Cytol Histol 2001;23:291–299. PMID:11531144",
    "QuPath separating stains, https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html"
  ],
  "method": [
    "Two-stain nonnegative OD fit (H + eosin); threshold H and E independently; 8-connected nuclear candidates with area filter."
  ],
  "tested": "Synthetic known-answer fixtures only; real histology validation pending",
  "needs": {
    "pixels": "frame",
    "channels": 3,
    "regions": 0
  },
  "inputs": [
    {
      "key": "r",
      "label": "原始红通道 / Raw red",
      "type": "channel",
      "default": 0
    },
    {
      "key": "g",
      "label": "原始绿通道 / Raw green",
      "type": "channel",
      "default": 1
    },
    {
      "key": "b",
      "label": "原始蓝通道 / Raw blue",
      "type": "channel",
      "default": 2
    },
    {
      "key": "wr",
      "label": "红色白参考 / White reference R",
      "type": "number",
      "default": 255,
      "min": 1
    },
    {
      "key": "wg",
      "label": "绿色白参考 / White reference G",
      "type": "number",
      "default": 255,
      "min": 1
    },
    {
      "key": "wb",
      "label": "蓝色白参考 / White reference B",
      "type": "number",
      "default": 255,
      "min": 1
    },
    {
      "key": "h1",
      "label": "苏木精OD R / Hematoxylin R",
      "type": "number",
      "default": 0.65111,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "h2",
      "label": "苏木精OD G / Hematoxylin G",
      "type": "number",
      "default": 0.70119,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "h3",
      "label": "苏木精OD B / Hematoxylin B",
      "type": "number",
      "default": 0.29049,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "s1",
      "label": "伊红OD R",
      "type": "number",
      "default": 0.2159,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "s2",
      "label": "伊红OD G",
      "type": "number",
      "default": 0.8012,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "s3",
      "label": "伊红OD B",
      "type": "number",
      "default": 0.5581,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "den",
      "label": "面积分母 / Area denominator",
      "type": "choice",
      "options": [
        "Auto tissue OD / 自动组织",
        "Drawn tissue ROI / 手绘组织ROI"
      ],
      "default": "Auto tissue OD / 自动组织"
    },
    {
      "key": "tissue",
      "label": "组织平均OD阈值 / Tissue mean OD threshold",
      "type": "number",
      "default": 0.06,
      "min": 0,
      "max": 10,
      "step": 0.01
    },
    {
      "key": "ht",
      "label": "苏木精OD阈值 / H threshold",
      "type": "number",
      "default": 0.25,
      "min": 0.0001,
      "max": 10,
      "step": 0.01
    },
    {
      "key": "et",
      "label": "伊红OD阈值 / E threshold",
      "type": "number",
      "default": 0.15,
      "min": 0.0001,
      "max": 10,
      "step": 0.01
    },
    {
      "key": "min",
      "label": "最小核面积(px²) / Min nucleus size",
      "type": "number",
      "default": 10,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大核面积(px²,0不限) / Max nucleus size",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "res",
      "label": "残差警示阈值 / Residual warning",
      "type": "number",
      "default": 0.2,
      "min": 0,
      "max": 10,
      "step": 0.01
    }
  ]
}
*/

function finite(p,keys){for(const k of keys)if(!Number.isFinite(p[k])||p[k]<0)throw Error("Invalid parameter: "+k)}
function setup(input){const p=input.params,{width:w,height:h,pixelSizeUm:s}=input.image,n=w*h,chs=[p.r,p.g,p.b],white=[p.wr,p.wg,p.wb];
 if(!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1||!Number.isSafeInteger(n))throw Error("Invalid image dimensions");
 if(new Set(chs).size!==3||chs.some(k=>!Number.isInteger(k)||!input.pixels[k]||input.pixels[k].length!==n))throw Error("Require native R/G/B channels / 需要原始RGB三通道");
 if(white.some(v=>!Number.isFinite(v)||v<1))throw Error("Invalid white reference");
 const arr=chs.map(k=>input.pixels[k]),regions=(input.regions||[]).filter(r=>!r.background),scale=Array.isArray(s)&&s.length===2&&s.every(v=>Number.isFinite(v)&&v>0)?s[0]*s[1]:NaN;
 return {p,w,h,n,arr,white,regions,scale,qc:new Uint8Array(3*n)};
}
function ids(r,c){if(!r)return Array.from({length:c.n},(_,i)=>i);const q=[],seen=new Set();for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<c.n&&!seen.has(i)){seen.add(i);q.push(i)}if(!q.length)throw Error("Empty analysis ROI / 空ROI");return q}
function regions(c,force=false){if(force||c.p.den==="Drawn tissue ROI / 手绘组织ROI"){if(!c.regions.length)throw Error("Draw/import actual tissue or cell ROI / 需要真实掩膜ROI");return c.regions}if(c.p.den!=="Auto tissue OD / 自动组织")throw Error("Unknown denominator");return c.regions.length?c.regions:[null]}
function sample(c,i){const x=c.arr.map(a=>a[i]);if(x.some(v=>!Number.isFinite(v)||v<0))throw Error("Invalid raw RGB pixel");const norm=x.map((v,k)=>Math.min(1,v/c.white[k])),od=x.map((v,k)=>-Math.log(Math.min(1,Math.max(1,v)/c.white[k])));
 return {norm,od,mean:(od[0]+od[1]+od[2])/3,dark:x.some(v=>v<=1),above:x.some((v,k)=>v>c.white[k])}}
function onTissue(c,s){return c.p.den==="Drawn tissue ROI / 手绘组织ROI"||s.mean>=c.p.tissue}
function paint(c,i,r,g,b){c.qc[3*i]=r;c.qc[3*i+1]=g;c.qc[3*i+2]=b}
function avg(a,b){return b?a/b:NaN}
function table(name,columns,rows){return {name,columns,rows}}
function finish(c,tables,notes){return {tables,notes,used:Object.entries(c.p).filter(([,v])=>typeof v==="number").map(([name,value])=>({name,value})),images:[{name:"QC mask / 质控掩膜",width:c.w,height:c.h,data:c.qc}]}}
function test(name,got,expected,tolerance=1e-9){return {name,got,expected,tolerance}}
function fixture(w,h,arrays,params,regions=[]){return {image:{width:w,height:h,pixelSizeUm:[.5,.5]},pixels:arrays.map(a=>Float64Array.from(a)),regions,params}}
function comp(m,w,h){const left=m.slice(),out=[];for(let i=0;i<m.length;i++)if(left[i]){const q=[i];left[i]=0;for(let j=0;j<q.length;j++){const k=q[j],x=k%w,y=Math.floor(k/w);for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx>=0&&xx<w&&yy>=0&&yy<h&&left[z]){left[z]=0;q.push(z)}}}out.push(q)}return out}
function defaultRGB(){return {r:0,g:1,b:2,wr:255,wg:255,wb:255}}

function vectors(p){const norm=(a)=>{if(a.some(v=>!Number.isFinite(v)||v<0))throw Error("Invalid stain vector");const n=Math.hypot(...a);if(n<=0)throw Error("Zero stain vector");return a.map(v=>v/n)};
 const a=norm([p.h1,p.h2,p.h3]),b=norm([p.s1,p.s2,p.s3]),dot=(x,y)=>x[0]*y[0]+x[1]*y[1]+x[2]*y[2],d=dot(a,b);if(1-d*d<.01)throw Error("Stain vectors nearly identical / 染色向量过于接近");
 return {a,b,d,dot};
}
// Exact two-variable nonnegative least squares; evaluate feasible interior and axes.
// OD = a*H + b*stain + residual; not a three-stain decomposition.
function separate(od,v){const {a,b,d,dot}=v,A=dot(od,a),B=dot(od,b),det=1-d*d,h=(A-d*B)/det,s=(B-d*A)/det;
 const cs=[[Math.max(0,A),0],[0,Math.max(0,B)],[0,0]];if(h>=0&&s>=0)cs.push([h,s]);let best=null,err=Infinity;
 for(const q of cs){let e=0;for(let k=0;k<3;k++)e+=(od[k]-q[0]*a[k]-q[1]*b[k])**2;if(e<err){err=e;best=q}}return {h:best[0],s:best[1],res:Math.sqrt(err)}}
function synth(H,S,v){return [0,1,2].map(k=>255*Math.exp(-H*v.a[k]-S*v.b[k]))}
function defaultStains(){return {h1:.65111,h2:.70119,h3:.29049,s1:.26917,s2:.56824,s3:.77759}}

function run(input){const c=setup(input),p=c.p,v=vectors(p),rows=[],objects=[];finite(p,["tissue","ht","et","min","max","res"]);if(p.ht<=0||p.et<=0||p.min<1||p.max&&p.max<p.min)throw Error("Invalid thresholds");
 for(const r of regions(c)){let n=0,t=0,h=0,e=0,both=0,hs=0,es=0,bad=0,count=0,reject=0,floor=0,above=0;const m=new Uint8Array(c.n);
 for(const i of ids(r,c)){n++;const x=sample(c,i);floor+=Number(x.dark);above+=Number(x.above);if(!onTissue(c,x))continue;t++;const q=separate(x.od,v),a=q.h>=p.ht,b=q.s>=p.et;h+=Number(a);e+=Number(b);both+=Number(a&&b);hs+=q.h;es+=q.s;bad+=Number(q.res>p.res);if(a)m[i]=1;paint(c,i,a?60:b?240:120,a?100:100,a?255:b?150:120)}
 for(const q of comp(m,c.w,c.h)){if(q.length<p.min||p.max&&q.length>p.max){reject++;for(const i of q)paint(c,i,220,110,0);continue}count++;for(const i of q)paint(c,i,0,220,0);objects.push([r?.name||"Whole image",count,q.length,q.length*c.scale])}
 rows.push([r?.name||"Whole image",n,t,t*c.scale,h,e,both,avg(100*h,t),avg(100*e,t),avg(hs,t),avg(es,t),count,reject,avg(100*bad,t),avg(100*floor,n),avg(100*above,n)]);
 }
 return finish(c,[table("HE / HE染色",["ROI","ROI_px","tissue_px","tissue_area_um2","H_positive_px","E_positive_px","overlap_px","H_percent_tissue","E_percent_tissue","mean_H_OD","mean_E_OD","accepted_nuclear_candidates","rejected_candidates","high_residual_percent_tissue","floor_percent_ROI","above_white_percent_ROI"],rows),table("Nuclear candidates / 核候选",["ROI","id","area_px2","area_um2"],objects)],["H/E masks may overlap. Green accepted nuclear candidates, orange rejected, pink eosin, gray other tissue. Dense nuclei merge, fragmented chromatin may split. Not a histopathology grading, cell-type or inflammation classifier. Residual and floor percentages require review.","仅为HE染色定量及核候选，不自动识别病理损伤、炎症细胞或组织学疾病。"])}
function check(){const p={...defaultRGB(),...defaultStains(),s1:.2159,s2:.8012,s3:.5581,den:"Auto tissue OD / 自动组织",tissue:.01,ht:.25,et:.25,min:1,max:0,res:.1},v=vectors(p),a=[[.5,0],[0,0],[0,.5],[.5,.5],[0,0],[.5,0]].map(z=>synth(...z,v)),r=run(fixture(6,1,[0,1,2].map(k=>a.map(x=>x[k])),p)).tables[0].rows[0];return [test("tissue",r[2],4),test("H",r[4],3),test("E",r[5],2),test("overlap",r[6],1),test("H fraction",r[7],75),test("E fraction",r[8],50),test("nuclear candidates",r[11],3),test("H mean",r[9],.375)]}
