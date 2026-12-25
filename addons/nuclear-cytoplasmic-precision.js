/* ZN-ADDON
{
  "id": "biomed-nc-three-channel",
  "name": "三通道核质比 / Three-channel N/C ratio",
  "version": "0.2.0",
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
    "Optional distance-seeded touching-nuclear component split; remains provisional and depends on nucleus shape."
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
 const pw=w+2,ph=h+2,total=pw*ph,m=new Uint8Array(total);
 for(const i of q)m[(Math.floor(i/w)+1)*pw+(i%w)+1]=1;
 const d=new Float64Array(total),INF=1e15;for(let i=0;i<total;i++)d[i]=m[i]?INF:0;
 function dt(a){const z=new Float64Array(a.length+1),v=new Int32Array(a.length),o=new Float64Array(a.length);let k=0;v[0]=0;z[0]=-Infinity;z[1]=Infinity;for(let q=1;q<a.length;q++){let s;do{const j=v[k];s=((a[q]+q*q)-(a[j]+j*j))/(2*(q-j));if(s<=z[k])k--;else break;}while(k>=0);if(k<0){k=0;v[0]=q;z[0]=-Infinity;z[1]=Infinity;}else{v[++k]=q;z[k]=s;z[k+1]=Infinity;}}k=0;for(let q=0;q<a.length;q++){while(z[k+1]<q)k++;o[q]=(q-v[k])**2+a[v[k]];}return o;}
 for(let y=0;y<ph;y++)d.set(dt(d.subarray(y*pw,(y+1)*pw)),y*pw);
 for(let x=0;x<pw;x++){const col=Float64Array.from({length:ph},(_,y)=>d[y*pw+x]),r=dt(col);for(let y=0;y<ph;y++)d[y*pw+x]=r[y];}
 const off=[-pw-1,-pw,-pw+1,-1,1,pw-1,pw,pw+1],peaks=[];
 for(const i of q){const a=(Math.floor(i/w)+1)*pw+(i%w)+1;if(d[a]<2)continue;let higher=false;for(const delta of off)if(d[a+delta]>d[a]+1e-9){higher=true;break;}if(!higher)peaks.push({i,a,d:d[a]});}
 peaks.sort((a,b)=>b.d-a.d||a.i-b.i);const seeds=[],sep2=minSep*minSep;
 for(const t of peaks){const x=t.i%w,y=Math.floor(t.i/w);if(seeds.every(s=>(x-s.i%w)**2+(y-Math.floor(s.i/w))**2>=sep2))seeds.push(t);}
 if(seeds.length<2)return [q];
 // Priority flooding on negative squared Euclidean distance; deterministic insertion order.
 const label=new Int32Array(total),heap=[];let tick=0;
 function push(a,id){const v={a,id,d:d[a],tick:tick++};let k=heap.length;heap.push(v);while(k>0){const par=(k-1)>>1,z=heap[par];if(z.d>v.d||(z.d===v.d&&z.tick<v.tick))break;heap[k]=z;k=par;}heap[k]=v;}
 function pop(){const top=heap[0],last=heap.pop();if(heap.length){let k=0;while(2*k+1<heap.length){let ch=2*k+1;if(ch+1<heap.length&&(heap[ch+1].d>heap[ch].d||(heap[ch+1].d===heap[ch].d&&heap[ch+1].tick<heap[ch].tick)))ch++;const v=heap[ch];if(last.d>v.d||(last.d===v.d&&last.tick<v.tick))break;heap[k]=v;k=ch;}heap[k]=last;}return top;}
 seeds.forEach((s,k)=>push(s.a,k+1));
 while(heap.length){const t=pop();if(!m[t.a]||label[t.a])continue;label[t.a]=t.id;for(const delta of off){const b=t.a+delta;if(m[b]&&!label[b])push(b,t.id);}}
 const out=Array.from({length:seeds.length},()=>[]);for(const i of q){const k=label[(Math.floor(i/w)+1)*pw+(i%w)+1];if(k)out[k-1].push(i);}
 return out.filter(z=>z.length);
}


function run(input){
 const p=input.params,w=input.image.width,h=input.image.height,n=w*h,N=input.pixels[p.nuc],C=input.pixels[p.cell],S=input.pixels[p.sig];
 if(new Set([p.nuc,p.cell,p.sig]).size!==3||[N,C,S].some(a=>!a||a.length!==n))throw Error("需要三个独立原始通道 / Three distinct channels required");
 if(![p.nt,p.ct,p.bg,p.min].every(Number.isFinite)||p.min<1||p.bg<0)throw Error("Invalid parameters");
 const neighbors=(i,fn)=>{const x=i%w;if(x)fn(i-1);if(x<w-1)fn(i+1);if(i>=w)fn(i-w);if(i<n-w)fn(i+w);};
 const regions=input.regions.filter(r=>!r.background),regs=regions.length?regions:[{name:"Whole image / 全图",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],summary=[],rgb=new Uint8Array(n*3);
 for(const r of regs){
 const roi=new Uint8Array(n),seen=new Uint8Array(n),L=new Int32Array(n),nuclear=new Uint8Array(n),foreground=new Uint8Array(n),queue=new Int32Array(n),groups=[];
 for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n)roi[i]=1;
 for(let i=0;i<n;i++)if(roi[i]){if(![N[i],C[i],S[i]].every(Number.isFinite))throw Error("Nonfinite raw pixel");nuclear[i]=N[i]>p.nt?1:0;foreground[i]=C[i]>p.ct||nuclear[i]?1:0;}
 for(let i=0;i<n;i++){if(!nuclear[i]||seen[i])continue;const a=[i];seen[i]=1;for(let j=0;j<a.length;j++)neighbors(a[j],k=>{if(nuclear[k]&&!seen[k]){seen[k]=1;a.push(k);}});if(a.length>=p.min)for(const piece of (p.split?wsSplit(a,w,h,p.sep):[a]))if(piece.length>=p.min)groups.push(piece);}
 let tail=0;for(let j=0;j<groups.length;j++)for(const i of groups[j]){L[i]=j+1;queue[tail++]=i;}
 for(let head=0;head<tail;head++){const i=queue[head];neighbors(i,k=>{if(foreground[k]&&!L[k]&&!nuclear[k]){L[k]=L[i];queue[tail++]=k;}});}
 const stats=groups.map(()=>({nn:0,nc:0,sn:0,sc:0,edge:false}));for(let i=0;i<n;i++){if(!L[i])continue;const a=stats[L[i]-1];if(nuclear[i]){a.nn++;a.sn+=S[i];}else{a.nc++;a.sc+=S[i];}if(i%w===0||i%w===w-1||i<w||i>=n-w)a.edge=true;neighbors(i,k=>{if(!roi[k])a.edge=true;});}
 let sum=0,count=0;for(let j=0;j<stats.length;j++){const a=stats[j],nm=a.sn/a.nn-p.bg,cm=a.nc?a.sc/a.nc-p.bg:NaN,valid=(!p.edge||!a.edge)&&cm>0&&nm>=0,ratio=valid?nm/cm:NaN;if(valid){sum+=ratio;count++;}rows.push([r.name,j+1,a.nn,a.nc,nm,cm,ratio,a.edge?"yes":"no",valid?"included":"excluded"]);}
 for(let i=0;i<n;i++)if(L[i]){const k=i*3;rgb[k]=nuclear[i]?30:180;rgb[k+1]=nuclear[i]?180:130;rgb[k+2]=nuclear[i]?255:20;}
 summary.push([r.name,groups.length,count,count?sum/count:NaN]);
 }
 return {notes:["候选胞质需要连续细胞体染色；鬼笔环肽仅标记纤维时可能低估胞质 / Requires continuous cell-body foreground.","粘连核可选距离峰拆分；等距像素按种子顺序分配；非CellProfiler等价实现 / Touching nuclei not split; ties resolved by seed order.","检查分割后方可使用；二维结果非三维核质比 / Inspect masks; 2D only."],used:[{name:"Nuclear threshold",value:p.nt},{name:"Cell threshold",value:p.ct},{name:"Protein background",value:p.bg}],tables:[{name:"汇总 / Summary",columns:["ROI","nuclei","valid_cells","mean_ratio"],rows:summary},{name:"逐细胞 / Cells",columns:["ROI","cell_id","nuclear_pixels","cytoplasmic_pixels","nuclear_MFI_corrected","cytoplasmic_MFI_corrected","NC_ratio","edge","status"],rows}],images:[{name:"核与候选胞质 / Nuclear and cytoplasmic masks",width:w,height:h,data:rgb}]};
}
function check(){const N=new Uint16Array(25),C=new Uint16Array(25),S=new Uint16Array(25);for(const i of [6,7,8,11,12,13,16,17,18]){C[i]=20;S[i]=12;}N[12]=20;S[12]=22;const input={image:{width:5,height:5},pixels:[N,C,S],regions:[],params:{nuc:0,cell:1,sig:2,nt:10,ct:10,min:1,bg:2,edge:true}};const a=run(input).tables[1].rows[0];const w=17,h=11,N2=new Uint8Array(w*h),C2=new Uint8Array(w*h),S2=new Uint8Array(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)if((x-5)**2+(y-5)**2<=16||(x-11)**2+(y-5)**2<=16){N2[y*w+x]=20;C2[y*w+x]=20;S2[y*w+x]=10;}const z=run({image:{width:w,height:h},pixels:[N2,C2,S2],regions:[],params:{...input.params,min:1,edge:false,split:true,sep:4}}).tables[0].rows[0];return [{name:"touching nuclei split",got:z[1],expected:2,tolerance:0},{name:"nuclear pixels",got:a[2],expected:1,tolerance:0},{name:"cytoplasmic pixels",got:a[3],expected:8,tolerance:0},{name:"nuclear corrected",got:a[4],expected:20,tolerance:0},{name:"cytoplasmic corrected",got:a[5],expected:10,tolerance:0},{name:"ratio",got:a[6],expected:2,tolerance:0}];}