/* ZN-ADDON
{
  "id": "biomed-cell-roi-qc",
  "name": "细胞掩膜质控 / Cell ROI quality control",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Audit imported per-cell masks before upstream object-shapes / 逐细胞ROI质控",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "ImageJ Analyze Particles documentation, https://imagej.net/ij/docs/guide/146-30.html"
  ],
  "method": [
    "Deduplicate indices within each ROI; flag disconnected components, overlapping masks, edge truncation and out-of-range area. No automatic deletion."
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
      "label": "分析通道 / Channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "min",
      "label": "最小细胞面积(px²) / Minimum cell area",
      "type": "number",
      "default": 10,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大面积(px²，0不限) / Max cell area",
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
 if(!m.some(Boolean))throw Error('Empty analysis ROI / 空ROI');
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

function run(input){const p=input.params,c=setup(input,[p.ch]);valid(p,["min","max"]);if(p.min<1||p.max&&p.max<p.min)throw Error("Invalid area limits");
 const regs=(input.regions||[]).filter(r=>!r.background);if(!regs.length)throw Error("Import or draw one ROI per cell / 先导入逐细胞掩膜");
 const masks=[],counts=new Uint32Array(c.n),rows=[];for(const r of regs){const q=[],seen=new Set();for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<c.n&&!seen.has(i)){seen.add(i);q.push(i);counts[i]++}masks.push(q)}
 let review=0,pass=0,overlapTotal=0,covered=0;for(let i=0;i<c.n;i++){covered+=Number(counts[i]>0);overlapTotal+=Number(counts[i]>1)}
 for(let k=0;k<regs.length;k++){const r=regs[k],q=masks[k],m=new Uint8Array(c.n);for(const i of q)m[i]=1;const comps=components(m,c.w,c.h).length,ov=q.filter(i=>counts[i]>1).length,border=q.some(i=>{const x=i%c.w,y=Math.floor(i/c.w);return x===0||y===0||x===c.w-1||y===c.h-1}),flags=[];
 if(!q.length)flags.push("empty");if(comps>1)flags.push("disconnected");if(ov)flags.push("overlap");if(border)flags.push("image_edge");if(q.length<p.min||p.max&&q.length>p.max)flags.push("area");
 if(flags.length)review++;else pass++;rows.push([k+1,r.name,q.length,c.scale?q.length*c.scale[0]*c.scale[1]:NaN,comps,ov,avg(100*ov,q.length),Number(border),flags.join(";")||"ok"]);color(c,q,flags.length?255:0,flags.length?140:220,0)
 }
 for(let i=0;i<c.n;i++)if(counts[i]>1)color(c,[i],255,0,255);
 return result(c,[table("ROI QC / 掩膜质控",["id","ROI","area_px2","area_um2","connected_components","overlap_px","overlap_percent","touches_image_edge","QC_flags"],rows),table("Summary / 汇总",["ROIs","pass","review","union_px","overlap_unique_px"],[[regs.length,pass,review,covered,overlapTotal]])],["One ROI should represent one cell. Green pass; orange review; magenta overlap. Flags are not automatic exclusions; inspect all masks. Use upstream Count and measure objects with drawn/imported regions for shape metrics; this addon does not modify regions.","该插件不重新分割细胞、不自动删除ROI。形态参数请使用ZN Viewer自带对象测量。"],p)}
function check(){const p={ch:0,min:1,max:0},f=fixture(5,5,[new Array(25).fill(0)],p,[{name:"a",pixels:[6,7,7],background:false},{name:"b",pixels:[7,18],background:false},{name:"c",pixels:[12],background:false},{name:"d",pixels:[0],background:false}]),o=run(f),r=o.tables[0].rows,s=o.tables[1].rows[0];return [test("duplicates removed",r[0][2],2),test("overlap",r[0][5],1),test("disconnected",r[1][4],2),test("edge",r[3][7],1),test("unique overlap",s[4],1),test("pass",s[1],1),test("review",s[2],3)]}
