/* ZN-ADDON
{
  "id": "biomed-brain-region-summary",
  "name": "脑区ROI多区域汇总 / Brain region ROI summary",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Grouped anatomical ROI union and fluorescence burden / 脑区掩膜并集及荧光汇总",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "ImageJ Analyze measurements, https://imagej.net/ij/docs/guide/146-30.html"
  ],
  "method": [
    "User-labelled regions (CA1/1 etc.), union within anatomical label, cross-label overlap rejection; area-weighted fluorescence and positive-fraction summary."
  ],
  "tested": "Synthetic known-answer fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 1
  },
  "inputs": [
    {
      "key": "ch",
      "label": "荧光通道 / Fluorescence channel",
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
      "label": "背景原始均值 / Raw background",
      "type": "number",
      "default": 0,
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

function run(input){const p=input.params,c=setup(input,[p.ch]);valid(p,["th","bg"]);const regs=(input.regions||[]).filter(r=>!r.background);if(!regs.length)throw Error("Draw/name anatomical ROIs / 绘制并命名脑区");
 const groups=new Map(),owner=new Map(),detail=[],rows=[],A=c.arrays[0];function stat(q){let n=0,k=0,s=0;for(const i of q){if(!Number.isFinite(A[i]))throw Error("Nonfinite pixel");n++;s+=A[i];k+=Number(A[i]>p.th)}return [n,k,avg(100*k,n),avg(s,n)-p.bg,s-n*p.bg]}
 for(const r of regs){const g=String(r.name).split("/")[0].trim();if(!g)throw Error("Invalid anatomical label");const q=new Set(Array.from(r.pixels).filter(i=>Number.isInteger(i)&&i>=0&&i<c.n));if(!q.size)throw Error("Empty ROI");if(!groups.has(g))groups.set(g,{ids:new Set(),n:0,total:0});const x=groups.get(g);x.n++;x.total+=q.size;for(const i of q){if(owner.has(i)&&owner.get(i)!==g)throw Error("Different anatomical labels overlap / 不同脑区重叠");owner.set(i,g);x.ids.add(i)}detail.push([g,r.name,...stat(q)])}
 for(const [g,x] of groups){const a=stat(x.ids);for(const i of x.ids)color(c,[i],A[i]>p.th?0:100,A[i]>p.th?220:100,0);rows.push([g,x.n,x.total-x.ids.size,...a,c.scale?a[0]*c.scale[0]*c.scale[1]:NaN])}
 return result(c,[table("Regional summary / 脑区汇总",["region","ROI_count","duplicate_px_removed","union_px","positive_px","positive_percent","bg_corrected_MFI","bg_corrected_IntDen","union_um2"],rows),table("ROI detail / 单ROI",["region","ROI","px","positive_px","positive_percent","bg_corrected_MFI","bg_corrected_IntDen"],detail)],["ROI names e.g. CA1/1, CA1/2, CA3/1, DG/1. Name prefix is supplied by user; no automatic atlas recognition. Same-label overlap deduplicated; different-label overlap rejected. MFI and area percent are area-weighted from union pixels, not unweighted ROI means. One image only; aggregate fields within independent animals externally.","可用统一阈值做脑区荧光定量；不会自动识别CA1/CA3/DG，也不会将ROI当独立动物。"],p)}
function check(){const p={ch:0,th:5,bg:2},f=fixture(5,1,[[0,10,20,0,10]],p,[{name:"CA1/1",pixels:[0,1]},{name:"CA1/2",pixels:[1,2]},{name:"DG/1",pixels:[3,4]}]),r=run(f).tables[0].rows;let bad=0;try{run({...f,regions:[...f.regions,{name:"CA3/1",pixels:[2]}]})}catch(e){bad=1}return [test("overlap removed",r[0][2],1),test("union",r[0][3],3),test("positive",r[0][4],2),test("area-weighted corrected MFI",r[0][6],8),test("DG percent",r[1][5],50),test("different-label overlap rejected",bad,1)]}
