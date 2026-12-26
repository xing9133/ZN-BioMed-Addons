/* ZN-ADDON
{
  "id": "biomed-gamma-h2ax",
  "name": "γH2AX核内斑点 / γH2AX nuclear foci",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Nuclear foci and diffuse coverage / 核内斑点与弥散信号",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Quantifying DNA damage following light sheet and confocal imaging of the mammalian embryo. Sci Rep 2024. doi:10.1038/s41598-024-71443-x",
    "Protocol for Quantifying γH2AX Foci in Irradiated Cells Using Immunofluorescence and Fiji Software, Bio-protocol 2025, https://www.bio-protocol.org/en/bpdetail?id=5421&type=0"
  ],
  "method": [
    "8-connected nuclei and within-nucleus threshold objects; size filters; flag high coverage separately."
  ],
  "tested": "Synthetic fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 2,
    "regions": 0
  },
  "inputs": [
    {
      "key": "n",
      "label": "DAPI / Nucleus",
      "type": "channel",
      "default": 0
    },
    {
      "key": "f",
      "label": "γH2AX / Focus channel",
      "type": "channel",
      "default": 1
    },
    {
      "key": "nt",
      "label": "核阈值 / Nuclear threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "ft",
      "label": "斑点阈值 / Focus threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "nm",
      "label": "最小核面积(px²) / Min nucleus area",
      "type": "number",
      "default": 10,
      "min": 1
    },
    {
      "key": "min",
      "label": "最小斑点面积(px²) / Min focus area",
      "type": "number",
      "default": 1,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大斑点面积(px²) / Max focus area",
      "type": "number",
      "default": 30,
      "min": 1
    },
    {
      "key": "pan",
      "label": "弥散覆盖阈值(%) / High coverage threshold",
      "type": "number",
      "default": 50,
      "min": 1
    },
    {
      "key": "edge",
      "label": "排除边缘核 / Exclude edge",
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

function run(input){
 const p=input.params,c=setup(input,[p.n,p.f]);valid(p,["nt","ft","nm","min","max","pan"]);if(p.nm<1||p.min<1||p.max<p.min||p.pan<=0||p.pan>100)throw Error("Invalid area or coverage limits");
 const [N,F]=c.arrays,rows=[],objects=[],foci=[];
 for(const r of c.regions){const roi=maskFor(r,c),qs=components(threshold(N,roi,p.nt),c.w,c.h),nmask=new Uint8Array(c.n);let total=0,scorable=0,positive=0,nf=0,pan=0,rejected=0;
  for(const q of qs){if(q.length<p.nm||p.edge&&edge(q,roi,c.w,c.h)){rejected++;continue}
   total++;let sum=0,k=0;for(const i of q){sum+=F[i];if(F[i]>p.ft){nmask[i]=1;k++}}
   const cover=100*k/q.length,high=cover>=p.pan;let count=NaN;
   color(c,q,0,0,130);
   if(high){pan++;color(c,q,255,150,0)}
   else {scorable++;count=0;
    // Flood fill only threshold-positive pixels belonging to this nucleus.
    for(const i of q)if(nmask[i]){const f=[i];nmask[i]=0;for(let j=0;j<f.length;j++){const z=f[j],x=z%c.w,y=Math.floor(z/c.w);for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,t=yy*c.w+xx;if(xx>=0&&xx<c.w&&yy>=0&&yy<c.h&&nmask[t]){nmask[t]=0;f.push(t)}}}
     if(f.length>=p.min&&f.length<=p.max){count++;foci.push([r.name,total,count,f.length,c.scale?f.length*c.scale[0]*c.scale[1]:NaN]);color(c,f,0,255,0)}else color(c,f,180,0,180);
    }nf+=count;positive+=Number(count>0);
   }
   for(const i of q)nmask[i]=0;objects.push([r.name,total,q.length,sum/q.length,cover,Number(high),count]);
  }
  rows.push([r.name,total,scorable,pan,nf,avg(nf,scorable),positive,avg(100*positive,scorable),rejected]);
 }
 return result(c,[table("Summary / 汇总",["ROI","nuclei","scorable_nuclei","high_coverage_nuclei","accepted_foci","foci_per_scorable_nucleus","focus_positive_nuclei","focus_positive_percent_scorable","rejected"],rows),table("Nuclei / 核",["ROI","nucleus_id","area_px2","raw_MFI","positive_coverage_percent","high_coverage_flag","foci"],objects),table("Foci / 斑点",["ROI","nucleus_id","focus_id","area_px2","area_um2"],foci)],["High coverage is a QC flag, not a validated pan-nuclear or apoptosis classification; excluded from focus denominator. Adjacent foci can merge; foci are not a direct DNA break count.","高覆盖核单独报告并排除斑点平均值；不是确证泛核染色或凋亡。"],p)
}
function check(){const p={n:0,f:1,nt:5,ft:5,nm:1,min:1,max:2,pan:90,edge:false},f=fixture(9,1,[[10,10,10,10,10,0,10,10,10],[20,0,0,0,20,0,20,20,20]],p),r=run(f).tables[0].rows[0];return [test("nuclei",r[1],2),test("scorable",r[2],1),test("high coverage",r[3],1),test("foci",r[4],2),test("mean foci",r[5],2),test("positive percent",r[7],100),test("area filtering",run({...f,params:{...p,min:2}}).tables[0].rows[0][4],0)]}
