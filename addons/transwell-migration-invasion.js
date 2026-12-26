/* ZN-ADDON
{
  "id": "biomed-transwell-migration-invasion",
  "name": "Transwell迁移与侵袭 / Transwell migration and invasion",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Cell/object candidates and stain coverage / 细胞候选计数及染色覆盖率",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Transwell In Vitro Cell Migration and Invasion Assays, https://pmc.ncbi.nlm.nih.gov/articles/PMC10335869/",
    "ImageJ Particle Analysis, https://imagej.net/imagej-wiki-static/Particle_Analysis"
  ],
  "method": [
    "Selected native channel with dark/bright threshold or Otsu preview; 8-connected components; area burden independent of filters. Migration and invasion share the same endpoint measurement."
  ],
  "tested": "Synthetic known-answer fixtures only; real-image validation pending",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 0
  },
  "inputs": [
    {
      "key": "ch",
      "label": "分析通道 / Channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "pol",
      "label": "目标明暗 / Foreground polarity",
      "type": "choice",
      "options": [
        "Dark / 暗",
        "Bright / 亮"
      ],
      "default": "Dark / 暗"
    },
    {
      "key": "tm",
      "label": "阈值方式 / Threshold mode",
      "type": "choice",
      "options": [
        "Fixed / 固定",
        "Otsu preview / 自动预览"
      ],
      "default": "Fixed / 固定"
    },
    {
      "key": "th",
      "label": "原始阈值 / Raw threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小对象面积(px²) / Min area",
      "type": "number",
      "default": 10,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大对象面积(px²，0不限) / Max area",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "edge",
      "label": "排除边缘对象 / Exclude edge",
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

function otsu(a,roi){let lo=Infinity,hi=-Infinity,n=0;for(let i=0;i<a.length;i++)if(roi[i]){lo=Math.min(lo,a[i]);hi=Math.max(hi,a[i]);n++}
 if(!(hi>lo))return NaN;
 const bins=new Float64Array(256),d=(hi-lo)/256;for(let i=0;i<a.length;i++)if(roi[i])bins[Math.min(255,Math.floor((a[i]-lo)/d))]++;
 let all=0;for(let k=0;k<256;k++)all+=bins[k]*k;
 let count=0,sum=0,best=-1,kbest=0;for(let k=0;k<255;k++){count+=bins[k];sum+=bins[k]*k;if(!count||count===n)continue;const v=count*(n-count)*(sum/count-(all-sum)/(n-count))**2;if(v>best){best=v;kbest=k}}
 return lo+(kbest+1)*d;
}
function foreground(a,roi,p){if(!["Dark / 暗","Bright / 亮"].includes(p.pol)||!["Fixed / 固定","Otsu preview / 自动预览"].includes(p.tm))throw Error("Invalid segmentation mode");
 const t=p.tm==="Fixed / 固定"?p.th:otsu(a,roi);if(!Number.isFinite(t))throw Error("Uniform ROI or invalid threshold; inspect and choose fixed threshold / 均匀图像需人工核对阈值");
 // Both polarities use the same boundary between Otsu classes.
 return {t,m:Uint8Array.from(roi,(v,i)=>v&&(p.pol==="Dark / 暗"?a[i]<t:a[i]>=t)?1:0)};
}

function measure(input,kind){
 const p=input.params,c=setup(input,[p.ch]);valid(p,["th","min","max"]);if(p.min<1||p.max!==0&&p.max<p.min)throw Error("Invalid object area limits");
 const [A]=c.arrays,rows=[],objects=[],used=[];
 for(const r of c.regions){const roi=maskFor(r,c),{m,t}=foreground(A,roi,p),n=roi.reduce((a,b)=>a+b,0),raw=m.reduce((a,b)=>a+b,0);
  let accepted=0,area=0,rejected=0,rejectedArea=0,touching=0;
  for(const q of components(m,c.w,c.h)){const border=edge(q,roi,c.w,c.h);if(border)touching++;const ok=q.length>=p.min&&(!p.max||q.length<=p.max)&&(!p.edge||!border);
   if(!ok){rejected++;rejectedArea+=q.length;color(c,q,200,110,0);continue}
   accepted++;area+=q.length;color(c,q,0,240,0);objects.push([r.name,accepted,q.length,c.scale?q.length*c.scale[0]*c.scale[1]:NaN,q.reduce((s,i)=>s+A[i],0)/q.length,Number(border)])
  }
  const physical=c.scale?c.scale[0]*c.scale[1]:NaN;
  rows.push([r.name,n,raw,100*raw/n,raw*physical,accepted,area,100*area/n,avg(area,accepted),accepted/(n*physical)*1e6,rejected,rejectedArea,touching,t]);
  used.push({name:r.name+" threshold",value:t});
 }
 const out=result(c,[table("Summary / 汇总",["ROI","ROI_px","raw_positive_px","raw_positive_percent","raw_positive_um2","accepted_candidates","accepted_area_px","accepted_area_percent","mean_candidate_area_px","candidates_per_mm2","rejected_candidates","rejected_area_px","edge_touching_candidates","raw_threshold"],rows),table("Accepted objects / 对象",["ROI","id","area_px2","area_um2","raw_mean","touches_ROI_edge"],objects)],kind==="colony"?["Green accepted, orange rejected. Area filter is an image proxy, not proof of ≥50 cells per colony; touching colonies merge. Report plating efficiency only with known seeded viable cells; use matched control for surviving fraction.","面积候选不是细胞数；需人工检查重叠克隆及真实≥50细胞标准。"]:["Green accepted, orange rejected. Crystal violet: choose dark channel with good contrast; fluorescence nuclei: choose bright. Membrane pores and debris can be counted falsely; touching cells merge. Migration versus invasion is determined by the experimental protocol, not image appearance.","面积不受对象筛选影响；通道选择和阈值需用对照校准。"],p);
 out.used.push(...used);return out;
}
function check(){const p={ch:0,pol:"Dark / 暗",tm:"Fixed / 固定",th:5,min:1,max:0,edge:false},f=fixture(7,1,[[1,1,10,10,1,10,10]],p),r=run(f).tables[0].rows[0];const g=run({...f,params:{...p,min:2}}).tables[0].rows[0],b=run({...f,params:{...p,pol:"Bright / 亮"}}).tables[0].rows[0],a=run({...f,params:{...p,tm:"Otsu preview / 自动预览"}}).tables[0].rows[0];return [test("raw area",r[2],3),test("coverage",r[3],300/7),test("candidates",r[5],2),test("scaled area",r[4],.75),test("filter",g[5],1),test("burden unaffected",g[2],3),test("bright mode",b[2],4),test("Otsu dark mode",a[5],2),test("edge rejection",run({...f,params:{...p,edge:true}}).tables[0].rows[0][5],0),test("ROI deduplication",run({...f,regions:[{name:"A",pixels:[0,0,1,2],background:false}]}).tables[0].rows[0][1],3)]}
function run(input){return measure(input,"transwell")}
