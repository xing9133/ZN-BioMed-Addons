/* ZN-ADDON
{
  "id": "biomed-luxol-fast-blue",
  "name": "Luxol Fast Blue髓鞘染色 / LFB myelin area",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Blue myelin-associated stain area / 蓝染髓鞘相关面积与覆盖率",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Myelin Quantification in White Matter Pathology of Progressive Multiple Sclerosis Post-Mortem Brain Samples. Int J Mol Sci 2021;22:12634. PMC8657470"
  ],
  "method": [
    "HSV candidate blue coverage inside explicitly drawn white matter anatomical ROI including pale demyelinated tissue."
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
      "default": 170,
      "min": 0,
      "max": 360
    },
    {
      "key": "hhi",
      "label": "色相终点(°) / Hue end",
      "type": "number",
      "default": 255,
      "min": 0,
      "max": 360
    },
    {
      "key": "sat",
      "label": "最小饱和度 / Min saturation",
      "type": "number",
      "default": 0.15,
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

function run(input){const c=setup(input),p=c.p;validateColor(p);const rows=[];for(const r of regions(c,true)){const q=ids(r,c);let k=0,od=0,total=0,blue=0,floor=0,above=0;for(const i of q){const a=sample(c,i);total+=a.mean;floor+=Number(a.dark);above+=Number(a.above);if(want(p,hsv(a.norm))){k++;od+=a.mean;blue+=a.norm[2]-a.norm[0];paint(c,i,0,220,0)}else paint(c,i,110,110,110)}
 rows.push([r.name,q.length,q.length*c.scale,k,k*c.scale,100*k/q.length,total/q.length,avg(od,k),avg(blue,k),100*floor/q.length,100*above/q.length])}
 return finish(c,[table("LFB / 髓鞘",["ROI","ROI_px","ROI_um2","blue_candidate_px","blue_candidate_um2","blue_area_percent_ROI","mean_RGB_OD_ROI","mean_RGB_OD_candidate","mean_blue_minus_red_candidate","floor_percent_ROI","above_white_percent_ROI"],rows)],["Use a verified white-matter ROI including pale or demyelinated regions, excluding vessels, tears and external background. No automatic tissue threshold because that can discard true myelin loss. Green blue-positive candidates. Color burden proxy, not myelin concentration, g-ratio or remyelination diagnosis.","髓鞘淡染区域保留在分母；不能把阳性面积直接等同于髓鞘绝对含量。"])}
function check(){const p={...defaultRGB(),hlo:170,hhi:255,sat:.2,vmin:.05,vmax:1},f=fixture(4,1,[[40,255,40,255],[110,255,110,255],[180,255,180,255]],p,[{name:"CC",pixels:[0,1,2,3]}]),r=run(f).tables[0].rows[0];return [test("pale retained",r[1],4),test("candidate count",r[3],2),test("percent",r[5],50),test("area",r[4],.5),test("blue-red",r[8],140/255)]}
