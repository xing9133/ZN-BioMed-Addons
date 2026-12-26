/* ZN-ADDON
{
  "id": "biomed-live-dead",
  "name": "活死细胞核计数 / Live-dead nuclear counting",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Hoechst/DAPI total nuclei and PI/SYTOX nuclear positivity / 总核与死细胞染料分类",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Thermo Fisher, Fluorescent Viability Assays on the Countess II FL Automated Cell Counter (NucBlue Live + PI), https://documents.thermofisher.com/TFS-Assets/LSG/Application-Notes/Countess-II-FL-Viability-AppNote.pdf"
  ],
  "method": [
    "8-connected total nuclear mask; marker-positive mean raw nuclear signal; report PI-positive and PI-negative fractions, not definitive survival."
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
      "label": "总核通道 / Total nuclei",
      "type": "channel",
      "default": 0
    },
    {
      "key": "d",
      "label": "PI/SYTOX通道 / Dead dye",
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
      "key": "dt",
      "label": "死染核均值阈值 / Dead dye mean threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小核面积(px²) / Minimum nucleus area",
      "type": "number",
      "default": 10,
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
 const p=input.params,c=setup(input,[p.n,p.d]);valid(p,["nt","dt","min"]);if(p.min<1)throw Error("Minimum area must be positive");
 const [N,D]=c.arrays,rows=[],objects=[];
 for(const r of c.regions){const roi=maskFor(r,c),qs=components(threshold(N,roi,p.nt),c.w,c.h);let pos=0,total=0,rejected=0;
  for(const q of qs){if(q.length<p.min||p.edge&&edge(q,roi,c.w,c.h)){rejected++;color(c,q,100,100,100);continue}
   const m=q.reduce((s,i)=>s+D[i],0)/q.length,d=m>p.dt;total++;pos+=Number(d);objects.push([r.name,total,q.length,m,Number(d)]);color(c,q,d?255:0,d?0:200,0)}
  rows.push([r.name,total,pos,total-pos,avg(100*pos,total),avg(100*(total-pos),total),rejected]);
 }
 return result(c,[table("Summary / 汇总",["ROI","total_nuclei","dead_dye_positive","dead_dye_negative","positive_percent","negative_percent","rejected_nuclei"],rows),table("Nuclei / 核",["ROI","id","area_px2","dead_dye_raw_MFI","positive"],objects)],["For compatible total nuclear stain plus PI/SYTOX; not Calcein-AM/PI cell-level assay. PI-negative is not proven viable. Touching nuclei can merge; detached cells are not counted.","仅适用总核染色+膜完整性染料；阴性不等同确证活细胞。"],p)
}
function check(){const p={n:0,d:1,nt:5,dt:5,min:1,edge:false},f=fixture(5,1,[[10,0,10,0,10],[20,0,0,0,20]],p),r=run(f).tables[0].rows[0];return [test("total",r[1],3),test("positive",r[2],2),test("negative",r[3],1),test("positive percent",r[4],200/3),test("edge exclusion",run({...f,params:{...p,edge:true}}).tables[0].rows[0][1],0),test("empty denominator undefined",Number.isNaN(run({...f,params:{...p,nt:100}}).tables[0].rows[0][4])?1:0,1)]}
