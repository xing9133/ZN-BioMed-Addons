/* ZN-ADDON
{
  "id": "biomed-transwell-migration-invasion",
  "name": "Transwell迁移与侵袭 / Transwell migration and invasion",
  "version": "0.2.0",
  "api": 1,
  "purpose": "Cell/object candidates and stain coverage / 细胞候选计数及染色覆盖率",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Transwell In Vitro Cell Migration and Invasion Assays, https://pmc.ncbi.nlm.nih.gov/articles/PMC10335869/",
    "ImageJ Particle Analysis, https://imagej.net/imagej-wiki-static/Particle_Analysis",
    "https://cellprofiler-manual.s3.amazonaws.com/CPmanual/IdentifyPrimaryObjects.html"
  ],
  "method": [
    "Selected native channel with dark/bright threshold or Otsu preview; 8-connected components; area burden independent of filters. Migration and invasion share the same endpoint measurement.",
    "Optional component-local distance-transform seeded priority flooding, reused from BODIPY; no claim of CellProfiler equivalence."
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
    },
    {
      "key": "split",
      "label": "粘连对象分离 / Split touching objects",
      "type": "check",
      "default": false
    },
    {
      "key": "sep",
      "label": "种子最小间距(px) / Seed separation",
      "type": "number",
      "default": 8,
      "min": 1,
      "when": {
        "key": "split",
        "is": true
      }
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

function wsSplit(q,w,h,minSep){
 if(!Number.isFinite(minSep)||minSep<2)throw Error("Invalid seed spacing");
 if(q.length<3)return [q];
 // Work only in the padded component bounding box, not the full image.
 let x0=w,y0=h,x1=-1,y1=-1;for(const i of q){const x=i%w,y=Math.floor(i/w);x0=Math.min(x0,x);x1=Math.max(x1,x);y0=Math.min(y0,y);y1=Math.max(y1,y)}
 const pw=x1-x0+3,ph=y1-y0+3,total=pw*ph,m=new Uint8Array(total),local=i=>(Math.floor(i/w)-y0+1)*pw+i%w-x0+1;
 for(const i of q)m[local(i)]=1;
 const d=new Float64Array(total);for(let i=0;i<total;i++)d[i]=m[i]?1e15:0;
 function dt(a){const z=new Float64Array(a.length+1),v=new Int32Array(a.length),o=new Float64Array(a.length);let k=0;v[0]=0;z[0]=-Infinity;z[1]=Infinity;for(let j=1;j<a.length;j++){let s;do{const i=v[k];s=((a[j]+j*j)-(a[i]+i*i))/(2*(j-i));if(s<=z[k])k--;else break}while(k>=0);if(k<0){k=0;v[0]=j;z[0]=-Infinity;z[1]=Infinity}else{v[++k]=j;z[k]=s;z[k+1]=Infinity}}k=0;for(let j=0;j<a.length;j++){while(z[k+1]<j)k++;o[j]=(j-v[k])**2+a[v[k]]}return o}
 for(let y=0;y<ph;y++)d.set(dt(d.subarray(y*pw,(y+1)*pw)),y*pw);
 for(let x=0;x<pw;x++){const col=Float64Array.from({length:ph},(_,y)=>d[y*pw+x]),a=dt(col);for(let y=0;y<ph;y++)d[y*pw+x]=a[y]}
 const off=[-pw-1,-pw,-pw+1,-1,1,pw-1,pw,pw+1],seen=new Uint8Array(total),peaks=[];
 // A connected equal-distance plateau contributes at most one marker. Reject entire plateau if adjacent to higher distance.
 for(const i of q){const a=local(i);if(seen[a]||d[a]<2)continue;const plate=[a];seen[a]=1;let high=false,sx=0,sy=0;
  for(let j=0;j<plate.length;j++){const v=plate[j];sx+=v%pw;sy+=Math.floor(v/pw);for(const o of off){const b=v+o;if(!m[b])continue;if(d[b]>d[v])high=true;else if(d[b]===d[v]&&!seen[b]){seen[b]=1;plate.push(b)}}}
  if(!high){const cx=sx/plate.length,cy=sy/plate.length;let pick=plate[0],best=Infinity;for(const v of plate){const z=(v%pw-cx)**2+(Math.floor(v/pw)-cy)**2;if(z<best||z===best&&v<pick){best=z;pick=v}}peaks.push(pick)}
 }
 peaks.sort((a,b)=>d[b]-d[a]||a-b);const seeds=[];for(const a of peaks)if(seeds.every(b=>(a%pw-b%pw)**2+(Math.floor(a/pw)-Math.floor(b/pw))**2>=minSep**2))seeds.push(a);
 if(seeds.length<2)return [q];
 const labels=new Int32Array(total),heap=[];let tick=0;const higher=(a,b)=>a.priority>b.priority||a.priority===b.priority&&a.tick<b.tick;
 function push(a,id,priority){const v={a,id,priority,tick:tick++};let k=heap.length;heap.push(v);while(k){const j=(k-1)>>1;if(higher(heap[j],v))break;heap[k]=heap[j];k=j}heap[k]=v}
 function pop(){const top=heap[0],last=heap.pop();if(heap.length){let k=0;while(2*k+1<heap.length){let j=2*k+1;if(j+1<heap.length&&higher(heap[j+1],heap[j]))j++;if(higher(last,heap[j]))break;heap[k]=heap[j];k=j}heap[k]=last}return top}
 seeds.forEach((a,i)=>labels[a]=i+1);seeds.forEach((a,i)=>{for(const o of off){const b=a+o;if(m[b]&&!labels[b])push(b,i+1,Math.min(d[a],d[b]))}});
 while(heap.length){const v=pop();if(labels[v.a])continue;labels[v.a]=v.id;for(const o of off){const b=v.a+o;if(m[b]&&!labels[b])push(b,v.id,Math.min(v.priority,d[b]))}}
 const out=seeds.map(()=>[]);for(const i of q){const k=labels[local(i)];if(!k)throw Error("Split did not conserve component");out[k-1].push(i)}return out;
}

function measure(input,kind){
 const p=input.params,c=setup(input,[p.ch]);valid(p,["th","min","max"]);if(p.min<1||p.max!==0&&p.max<p.min)throw Error("Invalid object area limits");
 const [A]=c.arrays,rows=[],objects=[],used=[];
 for(const r of c.regions){const roi=maskFor(r,c),{m,t}=foreground(A,roi,p),n=roi.reduce((a,b)=>a+b,0),raw=m.reduce((a,b)=>a+b,0);
  let accepted=0,area=0,rejected=0,rejectedArea=0,touching=0;
  if(p.split&&(!Number.isFinite(p.sep)||p.sep<1))throw Error('Invalid seed separation');
  for(const parent of components(m,c.w,c.h)){const border=edge(parent,roi,c.w,c.h);for(const q of (p.split?wsSplit(parent,c.w,c.h,p.sep):[parent])){if(border)touching++;const ok=q.length>=p.min&&(!p.max||q.length<=p.max)&&(!p.edge||!border);
   if(!ok){rejected++;rejectedArea+=q.length;color(c,q,200,110,0);continue}
   accepted++;area+=q.length;const palette=[[0,240,0],[80,150,255],[240,80,240]];color(c,q,...(p.split?palette[(accepted-1)%3]:palette[0]));objects.push([r.name,accepted,q.length,c.scale?q.length*c.scale[0]*c.scale[1]:NaN,q.reduce((s,i)=>s+A[i],0)/q.length,Number(border)])
  }
  }
  const physical=c.scale?c.scale[0]*c.scale[1]:NaN;
  rows.push([r.name,n,raw,100*raw/n,raw*physical,accepted,area,100*area/n,avg(area,accepted),accepted/(n*physical)*1e6,rejected,rejectedArea,touching,t]);
  used.push({name:r.name+" threshold",value:t});
 }
 const out=result(c,[table("Summary / 汇总",["ROI","ROI_px","raw_positive_px","raw_positive_percent","raw_positive_um2","accepted_candidates","accepted_area_px","accepted_area_percent","mean_candidate_area_px","candidates_per_mm2","rejected_candidates","rejected_area_px","edge_touching_candidates","raw_threshold"],rows),table("Accepted objects / 对象",["ROI","id","area_px2","area_um2","raw_mean","touches_ROI_edge"],objects)],kind==="colony"?["Green accepted, orange rejected. Area filter is an image proxy, not proof of ≥50 cells per colony; touching colonies merge. Report plating efficiency only with known seeded viable cells; use matched control for surviving fraction.","面积候选不是细胞数；需人工检查重叠克隆及真实≥50细胞标准。"]:["Green accepted, orange rejected. Crystal violet: choose dark channel with good contrast; fluorescence nuclei: choose bright. Membrane pores and debris can be counted falsely; touching cells merge. Migration versus invasion is determined by the experimental protocol, not image appearance.","面积不受对象筛选影响；通道选择和阈值需用对照校准。"],p);
 out.notes.push('Optional splitting is candidate-only; inspect alternating colors. Edge exclusion applies to the original connected region.');out.used.push(...used,{name:'split touching objects',value:Boolean(p.split)?1:0});return out;
}
function originalCheck(){const p={ch:0,pol:"Dark / 暗",tm:"Fixed / 固定",th:5,min:1,max:0,edge:false},f=fixture(7,1,[[1,1,10,10,1,10,10]],p),r=run(f).tables[0].rows[0];const g=run({...f,params:{...p,min:2}}).tables[0].rows[0],b=run({...f,params:{...p,pol:"Bright / 亮"}}).tables[0].rows[0],a=run({...f,params:{...p,tm:"Otsu preview / 自动预览"}}).tables[0].rows[0];return [test("raw area",r[2],3),test("coverage",r[3],300/7),test("candidates",r[5],2),test("scaled area",r[4],.75),test("filter",g[5],1),test("burden unaffected",g[2],3),test("bright mode",b[2],4),test("Otsu dark mode",a[5],2),test("edge rejection",run({...f,params:{...p,edge:true}}).tables[0].rows[0][5],0),test("ROI deduplication",run({...f,regions:[{name:"A",pixels:[0,0,1,2],background:false}]}).tables[0].rows[0][1],3)]}
function run(input){return measure(input,"transwell")}

function check(){const w=31,h=21,a=new Uint16Array(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)if((x-9)**2+(y-10)**2<=36||(x-20)**2+(y-10)**2<=36)a[y*w+x]=100;const p={ch:0,pol:"Bright / 亮",tm:"Fixed / 固定",th:50,min:1,max:0,edge:false,sep:8},f=fixture(w,h,[a],p),u=run(f).tables[0].rows[0],v=run({...f,params:{...p,split:true}}).tables[0].rows[0];return originalCheck().concat([test("touching disks unsplit",u[5],1),test("touching disks split",v[5],2),test("split area conservation",v[6],u[2])]);}
