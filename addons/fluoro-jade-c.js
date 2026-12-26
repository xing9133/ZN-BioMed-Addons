/* ZN-ADDON
{
  "id": "biomed-fluoro-jade-c",
  "name": "Fluoro-Jade C神经变性 / Fluoro-Jade C degeneration",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Fluorescent candidate burden and profile counts / 荧光候选负荷与轮廓计数",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Schmued et al. Fluoro-Jade C results in ultra high resolution and contrast labeling of degenerating neurons. Brain Res 2005. PMID:15713273; doi:10.1016/j.brainres.2004.11.054"
  ],
  "method": [
    "Fixed fluorescence threshold in anatomical ROI; raw and corrected MFI, positive area and size-filtered 8-connected candidates."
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
      "label": "原始通道 / Raw channel",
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
    },
    {
      "key": "min",
      "label": "最小轮廓面积 / Minimum profile area",
      "type": "number",
      "default": 10,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大轮廓面积(0不限) / Max area",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "edge",
      "label": "排除截断轮廓 / Exclude boundary",
      "type": "check",
      "default": true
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

function run(input){const p=input.params,c=setup(input,[p.ch]);valid(p,["th","bg","min","max"]);if(p.min<1||p.max&&p.max<p.min)throw Error("Invalid area limits");if(!(input.regions||[]).some(r=>!r.background))throw Error("Draw an anatomical ROI / 先绘制解剖ROI");
 const [A]=c.arrays,rows=[],objects=[];for(const r of c.regions){const roi=maskFor(r,c),m=threshold(A,roi,p.th);let n=0,k=0,sum=0,ps=0,count=0,rejected=0;for(let i=0;i<c.n;i++)if(roi[i]){n++;sum+=A[i];if(m[i]){k++;ps+=A[i]}}if(!n)throw Error("Empty ROI");
 for(const q of components(m,c.w,c.h)){if(q.length<p.min||p.max&&q.length>p.max||p.edge&&edge(q,roi,c.w,c.h)){rejected++;color(c,q,200,100,0);continue}count++;color(c,q,0,220,0);objects.push([r.name,count,q.length,q.reduce((s,i)=>s+A[i],0)/q.length-p.bg])}
 const a=c.scale?c.scale[0]*c.scale[1]:NaN;rows.push([r.name,n,n*a,k,k*a,100*k/n,sum/n,sum/n-p.bg,sum-n*p.bg,avg(ps,k)-p.bg,count,count/(n*a)*1e6,rejected])}
 return result(c,[table("FJC / 神经变性",["ROI","ROI_px","ROI_um2","positive_px","positive_um2","positive_area_percent","raw_MFI","corrected_MFI","corrected_IntDen","positive_corrected_MFI","accepted_candidates","candidate_density_per_mm2","rejected"],rows),table("Candidates / 候选",["ROI","id","area_px2","corrected_MFI"],objects)],["Green accepted positive profiles, orange rejected. Fluoro-Jade C may label somata and processes; fluorescence candidates do not directly equal degenerating neuron counts or a particular death mechanism. Verify morphology and controls. Corrected values retain sign.","阳性轮廓不等于确证死亡神经元；同批次固定阈值和背景方案。"],p)}
function check(){const p={ch:0,th:5,bg:2,min:1,max:0,edge:false},f=fixture(5,1,[[0,10,10,0,20]],p,[{name:"CA1",pixels:[0,1,2,3,4]}]),r=run(f).tables[0].rows[0];return [test("positive",r[3],3),test("percent",r[5],60),test("raw MFI",r[6],8),test("corrected MFI",r[7],6),test("IntDen",r[8],30),test("candidates",r[10],2),test("filtered count",run({...f,params:{...p,min:2}}).tables[0].rows[0][10],1),test("burden unaffected",run({...f,params:{...p,min:2}}).tables[0].rows[0][3],3)]}
