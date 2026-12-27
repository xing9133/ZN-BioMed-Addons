/* ZN-ADDON
{
  "id": "biomed-nc-three-channel",
  "name": "三通道核质比 / Three-channel N/C ratio",
  "version": "0.3.1",
  "api": 1,
  "purpose": "Nucleus-seeded candidate cell segmentation and raw protein N/C ratio. 核引导候选细胞分割及核质比。",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Carpenter et al. Genome Biology 2006. doi:10.1186/gb-2006-7-10-r100",
    "CellProfiler IdentifySecondaryObjects manual: https://cellprofiler-manual.s3.amazonaws.com/CPmanual/IdentifySecondaryObjects.html"
  ],
  "method": [
    "Fixed thresholds for nuclear and filled cell-body stains; 4-connected nuclear seeds.",
    "Multi-source geodesic breadth-first expansion within foreground; not equivalent to CellProfiler Propagation.",
    "Cytoplasm = assigned cell minus nuclear pixels; ratio = corrected nuclear mean / corrected cytoplasmic mean.",
    "Optional component-cropped distance marker flooding; one seed per regional maximum plateau; remains provisional.",
    "Included-cell nuclear and cytoplasmic binary masks; report unassigned foreground and nuclei."
  ],
  "tested": "Synthetic known-answer fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 3,
    "regions": 0
  },
  "inputs": [
    {
      "key": "nuc",
      "label": "核染色 / Nuclear stain",
      "type": "channel",
      "default": 0
    },
    {
      "key": "cell",
      "label": "细胞体染色 / Cell-body stain",
      "type": "channel",
      "default": 1
    },
    {
      "key": "sig",
      "label": "目标蛋白 / Protein",
      "type": "channel",
      "default": 2
    },
    {
      "key": "nt",
      "label": "核原始阈值 / Nuclear threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "ct",
      "label": "细胞原始阈值 / Cell threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小核面积 / Minimum nuclear pixels",
      "type": "number",
      "default": 10,
      "min": 1,
      "step": 1
    },
    {
      "key": "bg",
      "label": "目标通道背景 / Protein background",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "edge",
      "label": "排除触边细胞 / Exclude edge cells",
      "type": "check",
      "default": true
    },
    {
      "key": "split",
      "label": "尝试拆分粘连核 / Split touching nuclei",
      "type": "check",
      "default": false
    },
    {
      "key": "sep",
      "label": "核种子最小间距(px) / Seed spacing",
      "type": "number",
      "default": 4,
      "min": 2,
      "step": 1
    }
  ]
}
*/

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
function splitChecks(){const w=35,h=9,q=[];for(let y=2;y<7;y++)for(let x=2;x<33;x++)q.push(y*w+x);const a=wsSplit(q,w,h,4);return [{name:"flat ridge does not over-split",got:a.length,expected:1,tolerance:0},{name:"flat ridge area conserved",got:a.reduce((s,x)=>s+x.length,0),expected:155,tolerance:0}]}

function run(input){
 const p=input.params,w=input.image.width,h=input.image.height,n=w*h,N=input.pixels[p.nuc],C=input.pixels[p.cell],S=input.pixels[p.sig];
 if(new Set([p.nuc,p.cell,p.sig]).size!==3||[N,C,S].some(a=>!a||a.length!==n))throw Error("需要三个独立原始通道 / Three distinct channels required");
 if(![p.nt,p.ct,p.bg,p.min].every(Number.isFinite)||!Number.isInteger(p.min)||p.min<1||p.bg<0||p.nt<0||p.ct<0)throw Error("Invalid parameters");
 const neighbors=(i,fn)=>{const x=i%w;if(x)fn(i-1);if(x<w-1)fn(i+1);if(i>=w)fn(i-w);if(i<n-w)fn(i+w);};
 const regions=input.regions.filter(r=>!r.background),regs=regions.length?regions:[{name:"Whole image / 全图",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],summary=[],rgb=new Uint8Array(n*3),nmMask=new Uint8Array(n*3),cmMask=new Uint8Array(n*3);
 for(const r of regs){
 const roi=new Uint8Array(n),seen=new Uint8Array(n),L=new Int32Array(n),nuclear=new Uint8Array(n),foreground=new Uint8Array(n),queue=new Int32Array(n),groups=[];
 for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n)roi[i]=1;
 for(let i=0;i<n;i++)if(roi[i]){if(![N[i],C[i],S[i]].every(Number.isFinite))throw Error("Nonfinite raw pixel");nuclear[i]=N[i]>p.nt?1:0;foreground[i]=C[i]>p.ct||nuclear[i]?1:0;}
 for(let i=0;i<n;i++){if(!nuclear[i]||seen[i])continue;const a=[i];seen[i]=1;for(let j=0;j<a.length;j++)neighbors(a[j],k=>{if(nuclear[k]&&!seen[k]){seen[k]=1;a.push(k);}});if(a.length>=p.min)for(const piece of (p.split?wsSplit(a,w,h,p.sep):[a]))if(piece.length>=p.min)groups.push(piece);}
 let tail=0;for(let j=0;j<groups.length;j++)for(const i of groups[j]){L[i]=j+1;queue[tail++]=i;}
 for(let head=0;head<tail;head++){const i=queue[head];neighbors(i,k=>{if(foreground[k]&&!L[k]&&!nuclear[k]){L[k]=L[i];queue[tail++]=k;}});}
 const stats=groups.map(()=>({nn:0,nc:0,sn:0,sc:0,edge:false}));for(let i=0;i<n;i++){if(!L[i])continue;const a=stats[L[i]-1];if(nuclear[i]){a.nn++;a.sn+=S[i];}else{a.nc++;a.sc+=S[i];}if(i%w===0||i%w===w-1||i<w||i>=n-w)a.edge=true;neighbors(i,k=>{if(!roi[k])a.edge=true;});}
 let sum=0,count=0;const accepted=new Uint8Array(stats.length+1);for(let j=0;j<stats.length;j++){const a=stats[j],nm=a.sn/a.nn-p.bg,cm=a.nc?a.sc/a.nc-p.bg:NaN,valid=(!p.edge||!a.edge)&&cm>0&&nm>=0,ratio=valid?nm/cm:NaN;if(valid){sum+=ratio;count++;accepted[j+1]=1;}rows.push([r.name,j+1,a.nn,a.nc,nm,cm,ratio,a.edge?"yes":"no",valid?"included":"excluded"]);}
 let unassigned=0,discardedNuc=0;for(let i=0;i<n;i++){if(foreground[i]&&!L[i])unassigned++;if(nuclear[i]&&!L[i])discardedNuc++;if(L[i]&&accepted[L[i]])(nuclear[i]?nmMask:cmMask).fill(255,i*3,i*3+3);if(L[i]){const k=i*3;rgb[k]=nuclear[i]?30:180;rgb[k+1]=nuclear[i]?180:130;rgb[k+2]=nuclear[i]?255:20;}}
 summary.push([r.name,groups.length,count,count?sum/count:NaN,unassigned,discardedNuc]);
 }
 return {notes:["候选胞质需要连续细胞体染色；鬼笔环肽仅标记纤维时可能低估胞质 / Requires continuous cell-body foreground.","粘连核可选距离峰拆分；等距像素按种子顺序分配；非CellProfiler等价实现 / Optional touching-nucleus split; plateau markers and deterministic ties.","检查分割后方可使用；二维结果非三维核质比 / Inspect masks; 2D only. Binary masks include only ratio-valid cells and are unions across ROIs; unassigned pixels are not silently counted."],used:[{name:"Nuclear threshold",value:p.nt},{name:"Cell threshold",value:p.ct},{name:"Protein background",value:p.bg}],tables:[{name:"汇总 / Summary",columns:["ROI","nuclei","valid_cells","mean_ratio","unassigned_foreground_pixels","unassigned_nuclear_pixels"],rows:summary},{name:"逐细胞 / Cells",columns:["ROI","cell_id","nuclear_pixels","cytoplasmic_pixels","nuclear_MFI_corrected","cytoplasmic_MFI_corrected","NC_ratio","edge","status"],rows}],images:[{name:"核与候选胞质 / Nuclear and cytoplasmic masks",width:w,height:h,data:rgb},{name:"Included nuclear binary mask",width:w,height:h,data:nmMask},{name:"Included cytoplasmic binary mask",width:w,height:h,data:cmMask}]};
}
function oldCheck(){const N=new Uint16Array(25),C=new Uint16Array(25),S=new Uint16Array(25);for(const i of [6,7,8,11,12,13,16,17,18]){C[i]=20;S[i]=12;}N[12]=20;S[12]=22;const input={image:{width:5,height:5},pixels:[N,C,S],regions:[],params:{nuc:0,cell:1,sig:2,nt:10,ct:10,min:1,bg:2,edge:true}};const a=run(input).tables[1].rows[0];const w=17,h=11,N2=new Uint8Array(w*h),C2=new Uint8Array(w*h),S2=new Uint8Array(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)if((x-5)**2+(y-5)**2<=16||(x-11)**2+(y-5)**2<=16){N2[y*w+x]=20;C2[y*w+x]=20;S2[y*w+x]=10;}const z=run({image:{width:w,height:h},pixels:[N2,C2,S2],regions:[],params:{...input.params,min:1,edge:false,split:true,sep:4}}).tables[0].rows[0];return [{name:"touching nuclei split",got:z[1],expected:2,tolerance:0},{name:"nuclear pixels",got:a[2],expected:1,tolerance:0},{name:"cytoplasmic pixels",got:a[3],expected:8,tolerance:0},{name:"nuclear corrected",got:a[4],expected:20,tolerance:0},{name:"cytoplasmic corrected",got:a[5],expected:10,tolerance:0},{name:"ratio",got:a[6],expected:2,tolerance:0}];}
function check(){const N=new Uint8Array(25),C=new Uint8Array(25),S=new Uint8Array(25);for(const i of [6,7,8,11,12,13,16,17,18,0]){C[i]=20;S[i]=12;}N[12]=20;S[12]=22;const f={image:{width:5,height:5},pixels:[N,C,S],regions:[],params:{nuc:0,cell:1,sig:2,nt:10,ct:10,min:1,bg:2,edge:true}},o=run(f),count=i=>o.images[i].data.reduce((s,x)=>s+(x===255),0)/3;return oldCheck().concat(splitChecks(),[{name:"included nuclear mask",got:count(1),expected:1,tolerance:0},{name:"included cytoplasm mask",got:count(2),expected:8,tolerance:0},{name:"unseeded foreground reported",got:o.tables[0].rows[0][4],expected:1,tolerance:0}])}

