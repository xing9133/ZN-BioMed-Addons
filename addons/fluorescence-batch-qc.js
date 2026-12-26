/* ZN-ADDON
{
  "id": "biomed-fluorescence-batch-qc",
  "name": "荧光采集与批处理质控 / Fluorescence batch QC",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Native fluorescence intensity QC before batch quantification / 批量定量前采集质控",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "ImageJ Analyze measurements, https://imagej.net/ij/docs/guide/146-30.html"
  ],
  "method": [
    "Raw ROI percentiles, quantification of detector clipping, explicitly supplied background ROI mean and SD; no universal experimental acceptance cutoff."
  ],
  "tested": "Synthetic fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 0
  },
  "inputs": [
    {
      "key": "ch",
      "label": "原始通道 / Raw channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "ceiling",
      "label": "探测器饱和值(0未知) / Detector ceiling",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "floor",
      "label": "最低检测值 / Detector floor",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "th",
      "label": "原始阳性阈值 / Positive threshold",
      "type": "number",
      "default": 100,
      "min": 0
    }
  ]
}
*/

function setup(input,channels){
 const {width:w,height:h,pixelSizeUm:s}=input.image,n=w*h;
 if(!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1)throw Error("Invalid image dimensions");
 if(new Set(channels).size!==channels.length||channels.some(c=>!input.pixels[c]||input.pixels[c].length!==n))throw Error("Distinct valid channels required");
 const arrays=channels.map(c=>input.pixels[c]),regions=(input.regions||[]).filter(r=>!r.background);
 const scale=Array.isArray(s)&&s.length===2&&s.every(v=>Number.isFinite(v)&&v>0)?s:null;
 return {w,h,n,arrays,scale,regions:regions.length?regions:[{name:"Whole image",pixels:null}],rgb:new Uint8Array(3*n)};
}
function maskFor(r,c){
 const m=new Uint8Array(c.n);
 if(r.pixels===null)m.fill(1);else for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<c.n)m[i]=1;
 for(let i=0;i<c.n;i++)if(m[i]&&c.arrays.some(a=>!Number.isFinite(a[i])))throw Error("Nonfinite ROI pixel");
 return m;
}
function threshold(a,roi,t){return Uint8Array.from(roi,(v,i)=>v&&a[i]>t?1:0)}
function components(m,w,h){
 const left=m.slice(),out=[];
 for(let i=0;i<left.length;i++)if(left[i]){
  const q=[i];left[i]=0;
  for(let j=0;j<q.length;j++){const k=q[j],x=k%w,y=Math.floor(k/w);
   for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx>=0&&xx<w&&yy>=0&&yy<h&&left[z]){left[z]=0;q.push(z)}}
  }out.push(q);
 }return out;
}
function edge(q,roi,w,h){return q.some(k=>{const x=k%w,y=Math.floor(k/w);return x===0||y===0||x===w-1||y===h-1||!roi[k-1]||!roi[k+1]||!roi[k-w]||!roi[k+w]})}
function color(c,q,r,g,b){for(const i of q){c.rgb[3*i]=r;c.rgb[3*i+1]=g;c.rgb[3*i+2]=b}}
function table(name,columns,rows){return {name,columns,rows}}
function result(c,tables,notes,params){return {tables,notes,used:Object.entries(params).filter(([,value])=>typeof value==='number').map(([name,value])=>({name,value})),images:[{name:"QC mask / 质控掩膜",width:c.w,height:c.h,data:c.rgb}]}}
function avg(sum,n){return n?sum/n:NaN}
function valid(p,keys){if(keys.some(k=>!Number.isFinite(p[k])||p[k]<0))throw Error("Invalid numeric parameters")}
function test(name,got,expected,tolerance=1e-9){return {name,got,expected,tolerance}}
function fixture(w,h,pixels,params,regions=[]){return {image:{width:w,height:h,pixelSizeUm:[0.5,0.5]},pixels:pixels.map(a=>Uint16Array.from(a)),params,regions}}


function stats(q){let n=0,m=0,M=0,min=Infinity,max=-Infinity;for(const x of q){if(!Number.isFinite(x))throw Error("Nonfinite raw pixel");n++;const d=x-m;m+=d/n;M+=d*(x-m);min=Math.min(min,x);max=Math.max(max,x)}return {n,m:n?m:NaN,sd:n?Math.sqrt(Math.max(0,M/n)):NaN,min:n?min:NaN,max:n?max:NaN}}
function pct(sorted,q){const t=(sorted.length-1)*q,k=Math.floor(t);return sorted[k]+(sorted[Math.min(k+1,sorted.length-1)]-sorted[k])*(t-k)}
function run(input){const p=input.params,c=setup(input,[p.ch]),[A]=c.arrays;valid(p,["ceiling","floor","th"]);if(p.ceiling>0&&p.ceiling<=p.floor)throw Error("Detector ceiling must exceed floor");
 const bi=[...new Set((input.regions||[]).filter(r=>r.background).flatMap(r=>Array.from(r.pixels)))].filter(i=>Number.isInteger(i)&&i>=0&&i<c.n),b=stats(bi.map(i=>A[i])),bgSet=new Set(bi),rows=[];
 for(const r of c.regions){const roi=maskFor(r,c),q=[];let clip=0,floor=0,pos=0,overlap=0;for(let i=0;i<c.n;i++)if(roi[i]){const v=A[i];q.push(v);clip+=Number(p.ceiling>0&&v>=p.ceiling);floor+=Number(v<=p.floor);pos+=Number(v>p.th);overlap+=Number(bgSet.has(i));color(c,[i],p.ceiling>0&&v>=p.ceiling?255:v<=p.floor?40:0,v>p.th?180:70,v<=p.floor?230:0)}if(!q.length)throw Error("Empty ROI");
 const a=stats(q);q.sort((x,y)=>x-y);rows.push([r.name,a.n,a.min,a.max,pct(q,.01),pct(q,.5),pct(q,.99),a.m,a.sd,100*floor/a.n,p.ceiling>0?100*clip/a.n:NaN,100*pos/a.n,b.n,b.m,b.sd,Number.isFinite(b.m)?a.m-b.m:NaN,b.sd>0?(a.m-b.m)/b.sd:NaN,overlap,a.min===a.max?"uniform":"nonuniform"])}
 return result(c,[table("Acquisition QC / 采集质控",["ROI","pixels","min_raw","max_raw","p01_raw","median_raw","p99_raw","raw_MFI","raw_SD_population","floor_percent","ceiling_percent","positive_percent","background_pixels","background_mean","background_SD_population","bg_corrected_MFI","contrast_over_background_SD","background_overlap_px","dynamic_range_flag"],rows)],["Red clipping (only known ceiling), blue floor, green positive. Background ROI union; overlap explicitly reported. Contrast/background SD is descriptive, not calibrated SNR. No universal QC cutoff: predefine using controls, record acquisition and detector metadata.","For native ZN folder runner, identical table columns support combined exports. Cross-image biological sample IDs, acquisition conditions and replicate grouping must be verified separately; no guessed group assignment."],p)}
function check(){const p={ch:0,ceiling:20,floor:0,th:5},f=fixture(5,1,[[0,10,20,2,4]],p,[{name:"analysis",pixels:[0,1,2]},{name:"bg",background:true,pixels:[3,4]}]),r=run(f).tables[0].rows[0];return [test("raw mean",r[7],10),test("floor",r[9],100/3),test("ceiling",r[10],100/3),test("background mean",r[13],3),test("background SD",r[14],1),test("corrected MFI",r[15],7),test("contrast",r[16],7),test("unknown ceiling blank",Number.isNaN(run({...f,params:{...p,ceiling:0}}).tables[0].rows[0][10])?1:0,1)]}
