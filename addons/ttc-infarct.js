/* ZN-ADDON
{
  "id": "biomed-ttc-infarct",
  "name": "TTC脑梗死面积与水肿校正 / TTC infarct area and edema correction",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Hemisphere masks, direct lesion and indirect corrected area / 半球掩膜及间接校正",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Limb remote ischemic postconditioning protects integrity of the blood-brain barrier after stroke. PMC6126140"
  ],
  "method": [
    "Disjoint ipsilateral and contralateral hemisphere masks; lesion mask contained within ipsilateral hemisphere, or pale RGB candidate preview. Indirect correction = contra - (ipsi - lesion)."
  ],
  "tested": "Synthetic fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 2
  },
  "inputs": [
    {
      "key": "mode",
      "label": "梗死区定义 / Lesion definition",
      "type": "choice",
      "options": [
        "Manual mask / 人工掩膜",
        "Pale RGB preview / 淡染候选"
      ],
      "default": "Manual mask / 人工掩膜"
    },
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
      "key": "sat",
      "label": "候选最大饱和度 / Max saturation",
      "type": "number",
      "default": 0.25,
      "min": 0,
      "max": 1
    },
    {
      "key": "val",
      "label": "候选最小明度 / Min brightness",
      "type": "number",
      "default": 0.55,
      "min": 0,
      "max": 1
    },
    {
      "key": "zero",
      "label": "确认无梗死掩膜即零 / Confirm no lesion",
      "type": "check",
      "default": false
    },
    {
      "key": "step",
      "label": "实际切片间隔(mm，0未知) / Slice interval",
      "type": "number",
      "default": 0,
      "min": 0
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

function hsv(x){const [r,g,b]=x,M=Math.max(r,g,b),m=Math.min(r,g,b),d=M-m;let h=NaN;if(d>0){h=60*(M===r?(g-b)/d:M===g?(b-r)/d+2:(r-g)/d+4);if(h<0)h+=360}return {h,s:M?d/M:0,v:M}}
function hueIn(h,a,b){if(!Number.isFinite(h))return false;return a<=b?h>=a&&h<=b:h>=a||h<=b}

function run(input){const p=input.params,{width:w,height:h,pixelSizeUm:s}=input.image,n=w*h;if(!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1)throw Error("Invalid dimensions");finite(p,["step","sat","val"]);if(p.sat>1||p.val>1)throw Error("Invalid color parameters");const scale=Array.isArray(s)&&s.length===2&&s.every(v=>Number.isFinite(v)&&v>0)?s[0]*s[1]/1e6:NaN,rs=(input.regions||[]).filter(r=>!r.background),c={w,h,n,qc:new Uint8Array(3*n),p};
 const get=(name)=>rs.filter(r=>r.name.trim().toLowerCase()===name),I=get("ipsi"),C=get("contra"),L=rs.filter(r=>/^infarct(?:\/.*)?$/i.test(r.name.trim()));if(I.length!==1||C.length!==1)throw Error("Draw exactly one ROI named ipsi and one named contra / 标记患侧ipsi及健侧contra");
 const iq=ids(I[0],c),cq=ids(C[0],c),im=new Set(iq);if(cq.some(i=>im.has(i)))throw Error("Hemisphere ROI overlap / 半球掩膜重叠");
 let lesion=[],status="manual";if(p.mode==="Manual mask / 人工掩膜"){if(!L.length&&!p.zero)throw Error("Draw infarct ROI (or confirm no lesion) / 勾选无梗死或绘制梗死区");lesion=[...new Set(L.flatMap(r=>ids(r,c)))];if(lesion.some(i=>!im.has(i)))throw Error("Lesion must remain inside ipsi / 梗死掩膜必须位于患侧")}
 else if(p.mode==="Pale RGB preview / 淡染候选"){if(L.length)throw Error("Switch to manual mode to use infarct masks");const a=setup(input);for(const i of iq){const z=hsv(sample(a,i).norm);if(z.s<=p.sat&&z.v>=p.val)lesion.push(i)}status="preview_review_required"}else throw Error("Invalid lesion mode");
 for(const i of iq)paint(c,i,140,140,140);for(const i of cq)paint(c,i,40,100,200);for(const i of lesion)paint(c,i,255,190,0);
 const A=iq.length,B=cq.length,D=lesion.length,corrected=B-(A-D),mm=scale,vol=p.step>0?p.step*mm:NaN;
 return finish(c,[table("TTC / 梗死面积",["status","ipsi_px","contra_px","lesion_px","ipsi_mm2","contra_mm2","lesion_mm2","direct_lesion_percent_ipsi","indirect_corrected_px","indirect_corrected_mm2","corrected_percent_contra","edema_percent_contra","slice_interval_mm","ipsi_volume_contrib_mm3","contra_volume_contrib_mm3","lesion_volume_contrib_mm3","corrected_volume_contrib_mm3"],[[status,A,B,D,A*mm,B*mm,D*mm,100*D/A,corrected,corrected*mm,100*corrected/B,100*(A-B)/B,p.step||NaN,A*vol,B*vol,D*vol,corrected*vol]])],["Yellow infarct/candidate, gray ipsilateral hemisphere, blue contralateral. Pale color preview requires manual review: normal white matter, glare and tissue holes may appear pale. Use verified manually traced infarct regions for quantitative reporting.","Indirect correction retains negative values (QC flag for review, not silently zeroed). Slice contribution = area × actual representative slice interval; not an entire brain volume. Sum matched slices per animal and divide summed corrected volume by summed contralateral volume; do not average per-slice percentages.","ROI names: ipsi, contra, infarct or infarct/1 etc. All unrelated ROIs ignored."])}
function check(){const p={...defaultRGB(),mode:"Manual mask / 人工掩膜",sat:.25,val:.55,zero:false,step:1},rs=[{name:"ipsi",pixels:[0,1,2,3,4,5]},{name:"contra",pixels:[6,7,8,9,10]},{name:"infarct",pixels:[0,1,2]}],f=fixture(11,1,[new Array(11).fill(0)],p,rs),r=run(f).tables[0].rows[0];let bad=0;try{run({...f,regions:[...rs.slice(0,2),{name:"infarct",pixels:[6]}]})}catch(e){bad=1}return [test("direct",r[7],50),test("corrected px",r[8],2),test("corrected fraction",r[10],40),test("edema",r[11],20),test("physical lesion",r[6],.00000075),test("volume",r[16],.0000005),test("out-of-ipsi rejected",bad,1),test("negative signed correction",run({...f,params:{...p,zero:true},regions:rs.slice(0,2)}).tables[0].rows[0][8],-1)]}
