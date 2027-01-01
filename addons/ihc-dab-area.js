/* ZN-ADDON
{
  "id": "biomed-ihc-dab-area",
  "name": "IHC DAB面积及光密度 / IHC DAB area and OD",
  "version": "0.2.0",
  "api": 1,
  "purpose": "H-DAB stain OD and tissue fraction / DAB阳性面积及光密度",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Ruifrok & Johnston. Anal Quant Cytol Histol 2001;23:291–299. PMID:11531144",
    "QuPath separating stains, https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html"
  ],
  "method": [
    "White-reference normalized natural-log OD; nonnegative two-stain least squares; raw area and integrated stain OD with tissue denominator; residual QC."
  ],
  "tested": "Known-answer synthetic fixtures and independent SciPy NNLS on public FHL2 DAB histology; no pathologist ground truth.",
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
      "key": "pos",
      "label": "DAB阳性OD阈值 / DAB positive OD",
      "type": "number",
      "default": 0.2,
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

function run(input){const c=setup(input),p=c.p,v=vectors(p),rows=[],binary=new Uint8Array(3*c.n),tissueMask=new Uint8Array(3*c.n),residualMask=new Uint8Array(3*c.n);finite(p,["tissue","pos","res"]);if(p.pos<=0)throw Error("Positive OD threshold required");
 for(const r of regions(c)){let n=0,t=0,k=0,sum=0,ps=0,err=0,high=0,dark=0,above=0;for(const i of ids(r,c)){n++;const x=sample(c,i);dark+=Number(x.dark);above+=Number(x.above);if(!onTissue(c,x))continue;t++;tissueMask.fill(255,3*i,3*i+3);const q=separate(x.od,v);sum+=q.s;err+=q.res;high+=Number(q.res>p.res);const positive=q.s>=p.pos;if(positive){k++;ps+=q.s;binary.fill(255,3*i,3*i+3)}paint(c,i,positive?0:120,positive?220:120,positive?0:120);if(q.res>p.res){paint(c,i,220,90,180);residualMask.fill(255,3*i,3*i+3)}}
  rows.push([r?.name||"Whole image",n,t,avg(100*t,n),k,avg(100*k,t),k*c.scale,avg(sum,t),avg(ps,k),sum,ps,avg(err,t),avg(100*high,t),avg(100*dark,n),avg(100*above,n),t*c.scale,sum*c.scale,ps*c.scale]);
 }
 const out=finish(c,[table("IHC / 免疫组化",["ROI","ROI_px","tissue_px","tissue_percent_ROI","DAB_positive_px","DAB_area_percent_tissue","DAB_area_um2","tissue_mean_DAB_OD","positive_mean_DAB_OD","whole_tissue_DAB_IOD_OD_px","positive_DAB_IOD_OD_px","mean_fit_residual_OD","high_residual_percent_tissue","floor_percent_ROI","above_white_percent_ROI","tissue_area_um2","whole_tissue_DAB_IOD_OD_um2","positive_DAB_IOD_OD_um2"],rows)],["OD = -ln(max(I,1)/white), clipped at zero; fitted nonnegative stain OD is a relative optical proxy, not concentration. IOD = sum of fitted OD across indicated pixels, not raw grayscale intensity. Green positive, gray tissue, black excluded, magenta residual warning.","自动组织阈值可能排除淡染组织；明确组织ROI更可靠。白参考和染色向量需用单染及空白校准；残差过高需检查。"]);out.images.push({name:"DAB二值阳性掩膜 / DAB binary positive mask",width:c.w,height:c.h,data:binary});out.images.push({name:"组织二值掩膜 / Tissue binary mask",width:c.w,height:c.h,data:tissueMask},{name:"高残差掩膜 / High residual mask",width:c.w,height:c.h,data:residualMask});out.used.push({name:"area denominator",value:p.den});out.notes.push("Physical IOD = OD-pixel sum times calibrated pixel area; undefined without calibration. Masks are unions across ROIs; residual warnings do not exclude pixels.");return out}
function previousCheck(){const p={...defaultRGB(),...defaultStains(),den:"Auto tissue OD / 自动组织",tissue:.01,pos:.2,res:.1},v=vectors(p),items=[synth(0,0,v),synth(.6,0,v),synth(.1,.5,v),synth(0,.1,v)],f=fixture(4,1,[0,1,2].map(k=>items.map(x=>x[k])),p),r=run(f).tables[0].rows[0];return [test("binary positive mask white triplets",run(f).images[1].data.reduce((s,x)=>s+Number(x===255),0),3),test("tissue excludes white",r[2],3),test("DAB pixels",r[4],1),test("DAB fraction",r[5],100/3),test("positive OD",r[8],.5),test("whole IOD",r[9],.6),test("positive IOD",r[10],.5),test("fit",r[11],0),test("physical area",r[6],.25),test("explicit tissue denominator",run({...f,params:{...p,den:"Drawn tissue ROI / 手绘组织ROI"},regions:[{name:"t",pixels:[0,1,2,3]}]}).tables[0].rows[0][2],4)]}


function check(){const p={...defaultRGB(),...defaultStains(),den:"Auto tissue OD / 自动组织",tissue:.01,pos:.2,res:.1},v=vectors(p),items=[synth(0,0,v),synth(.6,0,v),synth(.1,.5,v),synth(0,.1,v)],f=fixture(4,1,[0,1,2].map(k=>items.map(x=>x[k])),p),o=run(f),r=o.tables[0].rows[0],bad=run(fixture(1,1,[[1],[255],[255]],p)),uncal=run({...f,image:{width:4,height:1}});return previousCheck().concat([test("tissue mask",o.images[2].data.filter(x=>x===255).length,9),test("whole physical IOD",r[16],.15),test("positive physical IOD",r[17],.125),test("high residual mask",bad.images[3].data.filter(x=>x===255).length,3),test("uncalibrated IOD undefined",Number.isNaN(uncal.tables[0].rows[0][16])?1:0,1),test("positive subset tissue",o.images[1].data.every((x,i)=>x<=o.images[2].data[i])?1:0,1)])}
