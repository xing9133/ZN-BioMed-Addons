/* ZN-ADDON
{
  "id": "biomed-nissl-neuron-candidates",
  "name": "尼氏染色神经元候选 / Nissl profile candidates",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Nissl color-positive profile density and stain burden / 尼氏阳性轮廓密度及面积",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Thalamocortical Projection Neuron and Interneuron Numbers in the Visual Thalamic Nuclei of the Adult C57BL/6 Mouse. PMC5906714"
  ],
  "method": [
    "White-reference HSV segmentation of Nissl color, 8-connected size/edge filtered profiles; manual anatomical ROI denominator, not stereological counting."
  ],
  "tested": "Synthetic known-answer fixtures only; real microscopy validation pending",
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
      "key": "hlo",
      "label": "色相起点(°) / Hue start",
      "type": "number",
      "default": 195,
      "min": 0,
      "max": 360
    },
    {
      "key": "hhi",
      "label": "色相终点(°) / Hue end",
      "type": "number",
      "default": 315,
      "min": 0,
      "max": 360
    },
    {
      "key": "sat",
      "label": "最小饱和度 / Min saturation",
      "type": "number",
      "default": 0.25,
      "min": 0,
      "max": 1
    },
    {
      "key": "vmin",
      "label": "最小明度 / Min value",
      "type": "number",
      "default": 0.05,
      "min": 0,
      "max": 1
    },
    {
      "key": "vmax",
      "label": "最大明度 / Max value",
      "type": "number",
      "default": 0.85,
      "min": 0,
      "max": 1
    },
    {
      "key": "min",
      "label": "最小轮廓面积(px²) / Min profile area",
      "type": "number",
      "default": 20,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大轮廓面积(px²，0不限) / Max profile area",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "edge",
      "label": "排除被截断轮廓 / Exclude cut profiles",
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

function hsv(x){const [r,g,b]=x,M=Math.max(r,g,b),m=Math.min(r,g,b),d=M-m;let h=NaN;if(d>0){h=60*(M===r?(g-b)/d:M===g?(b-r)/d+2:(r-g)/d+4);if(h<0)h+=360}return {h,s:M?d/M:0,v:M}}
function hueIn(h,a,b){if(!Number.isFinite(h))return false;return a<=b?h>=a&&h<=b:h>=a||h<=b}

function want(p,z){return hueIn(z.h,p.hlo,p.hhi)&&z.s>=p.sat&&z.v>=p.vmin&&z.v<=p.vmax}
function validateColor(p){finite(p,["hlo","hhi","sat","vmin","vmax"]);if(p.hlo>360||p.hhi>360||p.sat>1||p.vmin>p.vmax||p.vmax>1)throw Error("Invalid HSV range")}
function edge(q,roi,w,h){return q.some(i=>{const x=i%w,y=Math.floor(i/w);return x===0||x===w-1||y===0||y===h-1||!roi[i-1]||!roi[i+1]||!roi[i-w]||!roi[i+w]})}

function run(input){const c=setup(input),p=c.p;validateColor(p);finite(p,["min","max"]);if(p.min<1||p.max&&p.max<p.min)throw Error("Invalid profile size");
 const rows=[],objects=[];for(const r of regions(c,true)){const q=ids(r,c),m=new Uint8Array(c.n),roi=new Uint8Array(c.n);let k=0,count=0,a=0,rejected=0,od=0;for(const i of q){roi[i]=1;const x=sample(c,i);if(want(p,hsv(x.norm))){m[i]=1;k++;od+=x.mean;paint(c,i,150,100,0)}else paint(c,i,100,100,100)}
 for(const o of comp(m,c.w,c.h)){if(o.length<p.min||p.max&&o.length>p.max||p.edge&&edge(o,roi,c.w,c.h)){rejected++;continue}count++;a+=o.length;for(const i of o)paint(c,i,0,220,0);objects.push([r.name,count,o.length,o.length*c.scale])}
 rows.push([r.name,q.length,q.length*c.scale,k,100*k/q.length,count,a,avg(a,count),avg(count,q.length*c.scale)*1e6,rejected,avg(od,k)])}
 return finish(c,[table("Nissl / 尼氏染色",["ROI","ROI_px","ROI_um2","positive_px","positive_percent_ROI","accepted_profiles","accepted_area_px","mean_profile_area_px","profile_density_per_mm2","rejected_profiles","positive_mean_RGB_OD_proxy"],rows),table("Profiles / 轮廓",["ROI","id","area_px2","area_um2"],objects)],["One verified anatomical ROI per region. Green size-filtered profiles; orange excluded; gray other ROI. Nissl stain includes glia and other structures; size/color alone cannot identify neurons, neuron survival or absolute stereological total. Use blinded morphological verification and separate NeuN or validated stereology where required.","尼氏阳性轮廓不是确证神经元；可用于候选轮廓密度，不能推算全脑神经元总数。"])}
function check(){const p={...defaultRGB(),hlo:195,hhi:315,sat:.2,vmin:.05,vmax:1,min:1,max:0,edge:false},f=fixture(5,1,[[60,60,255,60,255],[50,50,255,50,255],[170,170,255,170,255]],p,[{name:"CA1",pixels:[0,1,2,3,4]}]),r=run(f).tables[0].rows[0];return [test("positive",r[3],3),test("fraction",r[4],60),test("profiles",r[5],2),test("mean area",r[7],1.5),test("density",r[8],1600000),test("size filter",run({...f,params:{...p,min:2}}).tables[0].rows[0][5],1),test("edge excluded",run({...f,params:{...p,edge:true}}).tables[0].rows[0][5],0)]}
