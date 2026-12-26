/* ZN-ADDON
{
  "id": "biomed-ihc-hscore",
  "name": "IHC阳性细胞及H-score / IHC cell positivity and H-score",
  "version": "0.1.0",
  "api": 1,
  "purpose": "H-DAB intensity classification of verified cell or compartment masks / 已核对逐细胞掩膜强度计分",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Ruifrok & Johnston. Anal Quant Cytol Histol 2001;23:291–299. PMID:11531144",
    "QuPath separating stains, https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html",
    "QuPath intensity classifications, https://qupath.readthedocs.io/en/stable/docs/concepts/classifications.html"
  ],
  "method": [
    "One verified ROI per target cell/compartment; average nonnegative DAB OD; ordered 1+,2+,3+ thresholds; H-score = 100*(n1+2*n2+3*n3)/N."
  ],
  "tested": "Synthetic known-answer fixtures only; real histology validation pending",
  "needs": {
    "pixels": "frame",
    "channels": 3,
    "regions": 1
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
      "label": "DAB OD R",
      "type": "number",
      "default": 0.26917,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "s2",
      "label": "DAB OD G",
      "type": "number",
      "default": 0.56824,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "s3",
      "label": "DAB OD B",
      "type": "number",
      "default": 0.77759,
      "min": 0,
      "max": 1,
      "step": 0.001
    },
    {
      "key": "compartment",
      "label": "计分部位 / Scoring compartment",
      "type": "choice",
      "options": [
        "Whole cell / 全细胞",
        "Nucleus / 核",
        "Cytoplasm or membrane / 胞质或膜"
      ],
      "default": "Whole cell / 全细胞"
    },
    {
      "key": "t1",
      "label": "1+ OD阈值 / Weak cutoff",
      "type": "number",
      "default": 0.1,
      "min": 0.0001,
      "max": 10,
      "step": 0.01
    },
    {
      "key": "t2",
      "label": "2+ OD阈值 / Moderate cutoff",
      "type": "number",
      "default": 0.3,
      "min": 0.0001,
      "max": 10,
      "step": 0.01
    },
    {
      "key": "t3",
      "label": "3+ OD阈值 / Strong cutoff",
      "type": "number",
      "default": 0.5,
      "min": 0.0001,
      "max": 10,
      "step": 0.01
    },
    {
      "key": "res",
      "label": "残差警示阈值 / Residual warning",
      "type": "number",
      "default": 0.2,
      "min": 0,
      "max": 10,
      "step": 0.01
    },
    {
      "key": "confirm",
      "label": "已核对逐细胞ROI / Verify one target cell per ROI",
      "type": "check",
      "default": false
    },
    {
      "key": "edge",
      "label": "排除切边细胞 / Exclude image-edge cells",
      "type": "check",
      "default": true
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

function oneComponent(q,w,h){const remaining=new Set(q),queue=[q[0]];remaining.delete(q[0]);for(let j=0;j<queue.length;j++){const i=queue[j],x=i%w,y=Math.floor(i/w);for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx>=0&&xx<w&&yy>=0&&yy<h&&remaining.delete(z))queue.push(z)}}return remaining.size===0}
function run(input){const c=setup(input),p=c.p,v=vectors(p);finite(p,["t1","t2","t3","res"]);if(!(p.t1>0&&p.t1<p.t2&&p.t2<p.t3))throw Error("Thresholds must satisfy 0 < 1+ < 2+ < 3+");
 if(!p.confirm)throw Error("Verify one target cell compartment per ROI before scoring / 请先核对逐细胞掩膜");
 const rs=regions(c,true),qs=rs.map(r=>ids(r,c)),counts=new Uint32Array(c.n),rows=[],score=[0,0,0,0];for(const q of qs)for(const i of q)counts[i]++;
 let excluded=0;
 for(let j=0;j<rs.length;j++){const r=rs[j],q=qs[j];let s=0,e=0,high=0,dark=0,over=0,edge=false;for(const i of q){over+=Number(counts[i]>1);const x=i%c.w,y=Math.floor(i/c.w);edge=edge||x===0||x===c.w-1||y===0||y===c.h-1;const z=sample(c,i),a=separate(z.od,v);s+=a.s;e+=a.res;high+=Number(a.res>p.res);dark+=Number(z.dark)}
  const flags=[];if(over)flags.push("overlap");if(p.edge&&edge)flags.push("edge");if(!oneComponent(q,c.w,c.h))flags.push("disconnected");if(high)flags.push("high_residual");if(dark)flags.push("intensity_floor");const rejected=flags.includes("overlap")||flags.includes("edge")||flags.includes("disconnected");const m=s/q.length,k=rejected?NaN:m>=p.t3?3:m>=p.t2?2:m>=p.t1?1:0;
  if(rejected)excluded++;else score[k]++;rows.push([j+1,r.name,q.length,m,e/q.length,100*high/q.length,over,k,flags.join(";")||"ok"]);const color=rejected?[160,0,200]:[[80,100,130],[200,210,0],[255,150,0],[210,30,0]][k];for(const i of q)paint(c,i,...color);
 }
 const n=score.reduce((a,b)=>a+b,0),hs=avg(100*(score[1]+2*score[2]+3*score[3]),n);
 return finish(c,[table("H-score / 计分",["compartment","input_ROIs","accepted_cells","excluded_ROIs","negative","weak_1plus","moderate_2plus","strong_3plus","positive_percent_accepted","H_score_accepted_0_300"],[[p.compartment,rs.length,n,excluded,...score,avg(100*(n-score[0]),n),hs]]),table("Cells / 逐细胞",["id","ROI","area_px2","mean_DAB_OD","mean_residual_OD","high_residual_percent","overlap_px","score_0_3","QC_flags"],rows)],["Supply verified separate target-cell ROIs; no automatic cell segmentation or tissue-class discovery. Score is based on accepted ROIs; review excluded and saturation/residual flags. Do not combine different compartments or target populations.","H-score不使用面积百分比冒充细胞比例；核、胞质或膜须使用对应掩膜；同一批次统一阈值。"])}
function check(){const p={...defaultRGB(),...defaultStains(),compartment:"Nucleus / 核",t1:.1,t2:.3,t3:.5,res:.2,confirm:true,edge:false},v=vectors(p),items=[0,.2,.4,.6].map(s=>synth(.2,s,v)),rs=items.map((_,i)=>({name:"cell"+i,pixels:[i]})),f=fixture(4,1,[0,1,2].map(k=>items.map(z=>z[k])),p,rs),r=run(f).tables[0].rows[0];return [test("accepted",r[2],4),test("negative",r[4],1),test("weak",r[5],1),test("moderate",r[6],1),test("strong",r[7],1),test("positive%",r[8],75),test("H-score",r[9],150),test("overlap excluded",run({...f,regions:[...rs,{name:"dup",pixels:[0]}]}).tables[0].rows[0][3],2),test("edge excluded",run({...f,params:{...p,edge:true}}).tables[0].rows[0][2],0)]}
