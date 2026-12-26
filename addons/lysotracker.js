/* ZN-ADDON
{
  "id": "biomed-lysotracker",
  "name": "LysoTracker酸性细胞器 / LysoTracker acidic organelles",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Relative fluorescence, area burden, optional objects / 相对荧光、面积及候选颗粒",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Thermo Fisher Molecular Probes Handbook section 12.3, Probes for Lysosomes, Peroxisomes and Yeast Vacuoles"
  ],
  "method": [
    "Fixed raw threshold, explicit background correction, 8-connected size-filtered object candidates; whole-ROI burden independent of filtering."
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
      "label": "LysoTracker通道 / Channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "th",
      "label": "阳性阈值 / Positive threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "bg",
      "label": "背景原始均值 / Raw background mean",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小对象面积(px²) / Min object area",
      "type": "number",
      "default": 1,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大对象面积(px²) / Max object area",
      "type": "number",
      "default": 1000,
      "min": 1
    },
    {
      "key": "edge",
      "label": "排除边缘对象 / Exclude edge objects",
      "type": "check",
      "default": false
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

function run(input){const p=input.params,c=setup(input,[p.ch]);valid(p,["th","bg","min","max"]);if(p.min<1||p.max<p.min)throw Error("Invalid area limits");const [A]=c.arrays,rows=[],objects=[];
 for(const r of c.regions){const roi=maskFor(r,c),m=threshold(A,roi,p.th);let n=0,k=0,s=0,ps=0,count=0;
  for(let i=0;i<c.n;i++)if(roi[i]){n++;s+=A[i];if(m[i]){k++;ps+=A[i]}}
  for(const q of components(m,c.w,c.h)){if(q.length<p.min||q.length>p.max||p.edge&&edge(q,roi,c.w,c.h)){color(c,q,180,90,0);continue}count++;color(c,q,0,255,0);objects.push([r.name,count,q.length,c.scale?q.length*c.scale[0]*c.scale[1]:NaN,q.reduce((sum,i)=>sum+A[i],0)/q.length-p.bg])}
  rows.push([r.name,n,avg(s,n),avg(s,n)-p.bg,n?s-n*p.bg:NaN,k,avg(100*k,n),avg(ps,k)-p.bg,count,c.scale?k*c.scale[0]*c.scale[1]:NaN]);
 }
 return result(c,[table("Summary / 汇总",["ROI","ROI_px","raw_MFI","corrected_MFI","corrected_IntDen","positive_px","positive_area_percent","positive_corrected_MFI","accepted_objects","positive_area_um2"],rows),table("Objects / 对象",["ROI","id","area_px2","area_um2","corrected_MFI"],objects)],["LysoTracker depends on acidic organelles and staining conditions. Signal is not an absolute lysosome count, mass or pH measurement. Connected regions are candidates; burden includes rejected objects.","信号与酸性细胞器及染色条件有关；不能直接等同溶酶体数量、质量或pH。"],p)}
function check(){const p={ch:0,th:5,bg:2,min:1,max:10,edge:false},f=fixture(5,1,[[10,10,0,0,20]],p),r=run(f).tables[0].rows[0];return [test("MFI",r[2],8),test("corrected MFI",r[3],6),test("IntDen",r[4],30),test("positive percentage",r[6],60),test("objects",r[8],2),test("area",r[9],0.75),test("burden independent of filters",run({...f,params:{...p,min:3}}).tables[0].rows[0][6],60)]}
