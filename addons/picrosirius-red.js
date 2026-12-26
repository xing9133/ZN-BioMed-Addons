/* ZN-ADDON
{
  "id": "biomed-picrosirius-red",
  "name": "天狼猩红胶原 / Picrosirius red collagen",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Brightfield red area or polarized birefringent candidate area / 明场或偏振面积",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Picrosirius red staining: a useful tool to appraise collagen networks in normal and pathological tissues. PMID:25023614"
  ],
  "method": [
    "White-reference normalized RGB; hue interval can wrap red; saturation/value thresholds; tissue denominator by mean OD or verified tissue ROI. Area fraction is primary, not stain-specific deconvolution.",
    "Polarized mode uses brightness and saturation only and requires a registered real tissue mask. Does not distinguish collagen types."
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
      "key": "hlo",
      "label": "色相起点(°) / Hue start",
      "type": "number",
      "default": 330,
      "min": 0,
      "max": 360,
      "step": 1
    },
    {
      "key": "hhi",
      "label": "色相终点(°) / Hue end",
      "type": "number",
      "default": 25,
      "min": 0,
      "max": 360,
      "step": 1
    },
    {
      "key": "sat",
      "label": "最小饱和度 / Min saturation",
      "type": "number",
      "default": 0.25,
      "min": 0,
      "max": 1,
      "step": 0.01
    },
    {
      "key": "vmin",
      "label": "最小明度 / Min value",
      "type": "number",
      "default": 0.05,
      "min": 0,
      "max": 1,
      "step": 0.01
    },
    {
      "key": "vmax",
      "label": "最大明度 / Max value",
      "type": "number",
      "default": 1,
      "min": 0,
      "max": 1,
      "step": 0.01
    },
    {
      "key": "mode",
      "label": "成像模式 / Imaging mode",
      "type": "choice",
      "options": [
        "Brightfield / 明场",
        "Polarized / 偏振"
      ],
      "default": "Brightfield / 明场"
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
function colorArea(input,kind){
 const c=setup(input),p=c.p,isPol=kind==="sirius"&&p.mode==="Polarized / 偏振",rows=[];
 finite(p,["tissue","hlo","hhi","sat","vmin","vmax"]);if(p.hlo>360||p.hhi>360||p.sat>1||p.vmin>p.vmax||p.vmax>1)throw Error("Invalid HSV thresholds");
 if(kind==="sirius"&&!["Brightfield / 明场","Polarized / 偏振"].includes(p.mode))throw Error("Invalid imaging mode");
 if(isPol&&p.den!=="Drawn tissue ROI / 手绘组织ROI")throw Error("Polarized denominator needs registered tissue ROI from matched brightfield / 偏振必须使用匹配组织ROI");
 for(const r of regions(c)){let n=0,t=0,k=0,mean=0,pos=0,floor=0,above=0,satSum=0,vSum=0;
 for(const i of ids(r,c)){n++;const a=sample(c,i);floor+=Number(a.dark);above+=Number(a.above);if(!onTissue(c,a))continue;t++;mean+=a.mean;const z=hsv(a.norm),ok=z.s>=p.sat&&z.v>=p.vmin&&z.v<=p.vmax&&(isPol||hueIn(z.h,p.hlo,p.hhi));if(ok){k++;pos+=a.mean;satSum+=z.s;vSum+=z.v}paint(c,i,ok?0:120,ok?235:120,ok?0:120)}
 rows.push([r?.name||"Whole image",isPol?"polarized":"brightfield",n,t,t*c.scale,avg(100*t,n),k,k*c.scale,avg(100*k,t),isPol?NaN:avg(mean,t),isPol?NaN:avg(pos,k),isPol?NaN:pos,avg(satSum,k),avg(vSum,k),avg(100*floor,n),avg(100*above,n)]);
 }
 return finish(c,[table("Stain area / 染色面积",["ROI","imaging_mode","ROI_px","tissue_px","tissue_area_um2","tissue_percent_ROI","positive_px","positive_area_um2","positive_percent_tissue","mean_RGB_OD_tissue","mean_RGB_OD_positive","sum_RGB_mean_OD_positive","positive_mean_saturation","positive_mean_value","floor_percent_ROI","above_white_percent_ROI"],rows)],["Green positive color candidates, gray denominator tissue, black excluded. HSV color threshold is an initial quantitative segmentation, not color deconvolution. Brightfield OD columns are mean RGB optical density proxies, not isolated stain OD. Fixed white reference and color thresholds should be calibrated across the experiment.",kind==="oil"?"Oil Red O red signal: contiguous sheets are measured by area without force splitting; red artifacts may be counted.":kind==="masson"?"Masson blue or green range must match stain variant; hematoxylin or other blue structures may confound; inspect and use appropriate ROIs.":kind==="pas"?"PAS magenta candidates may include other pink structures; mesangial expansion requires verified glomerular and mesangial ROI excluding nuclei.": "Brightfield red signal and polarized birefringence are distinct endpoints; polarized tissue ROI required; hue is not collagen type. Polarization intensity changes with orientation and imaging conditions.","颜色阈值是候选区域而非病理诊断，需对照及分割质控。"])}
function baseP(lo,hi){return {...defaultRGB(),den:"Auto tissue OD / 自动组织",tissue:.02,hlo:lo,hhi:hi,sat:.25,vmin:.05,vmax:1}}
function checks(kind,lo,hi,target){const p={...baseP(lo,hi),mode:"Brightfield / 明场"},arr=[[255,255,255],target,[80,80,80],[target[0],target[1],target[2]]],f=fixture(4,1,[0,1,2].map(k=>arr.map(x=>x[k])),p),r=run(f).tables[0].rows[0],q=run({...f,params:{...p,den:"Drawn tissue ROI / 手绘组织ROI"},regions:[{name:"actual tissue",pixels:[0,1,1,2,3]}]}).tables[0].rows[0];return [test("white excluded",r[3],3),test("positive",r[6],2),test("fraction",r[8],200/3),test("physical area",r[7],.5),test("drawn includes pale pixels",q[3],4),test("drawn fraction",q[8],50),test("hue wraps red",hueIn(350,330,20)&&hueIn(10,330,20)&&!hueIn(120,330,20)?1:0,1),test("gray no hue",Number.isNaN(hsv([.5,.5,.5]).h)?1:0,1)]}
function run(input){return colorArea(input,"sirius")}
function check(){const a=checks("sirius",330,25,[215,40,65]);const p={...baseP(330,25),mode:"Polarized / 偏振",den:"Drawn tissue ROI / 手绘组织ROI"},f=fixture(3,1,[[0,220,0],[0,0,200],[0,0,0]],p,[{name:"tissue",pixels:[0,1,2]}]),r=run(f).tables[0].rows[0];a.push(test("polarized area",r[6],2),test("polarized denom",r[3],3),test("no darkfield OD",Number.isNaN(r[9])?1:0,1));let bad=0;try{run({...f,params:{...p,den:"Auto tissue OD / 自动组织"}})}catch(e){bad=1}a.push(test("require actual tissue ROI",bad,1));return a}
