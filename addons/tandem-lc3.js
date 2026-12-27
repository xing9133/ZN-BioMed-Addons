/* ZN-ADDON
{
  "id": "biomed-tandem-lc3",
  "name": "LC3双荧光斑点 / Tandem LC3 puncta",
  "version": "0.3.1",
  "api": 1,
  "purpose": "Red connected puncta classified by green overlap; candidate counts only.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Klionsky et al. Autophagy 2021. doi:10.1080/15548627.2020.1797280"
  ],
  "method": [
    "Threshold separate raw channels; 8-connected red components; classify by fraction overlapping green mask.",
    "Optional component-cropped distance marker flooding; one seed per regional maximum plateau, fixed spacing, exact area conservation.",
    "Export mutually exclusive class masks; reject nonfinite pixels and malformed thresholds."
  ],
  "tested": "Synthetic fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 2,
    "regions": 0
  },
  "inputs": [
    {
      "key": "r",
      "label": "红色 / Red",
      "type": "channel",
      "default": 0
    },
    {
      "key": "g",
      "label": "绿色 / Green",
      "type": "channel",
      "default": 1
    },
    {
      "key": "rt",
      "label": "红阈值 / Red threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "gt",
      "label": "绿阈值 / Green threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小面积 / Minimum pixels",
      "type": "number",
      "default": 3,
      "min": 1
    },
    {
      "key": "max",
      "label": "最大面积 / Maximum pixels",
      "type": "number",
      "default": 100,
      "min": 1
    },
    {
      "key": "overlap",
      "label": "双阳性重叠比例 / Dual overlap fraction",
      "type": "number",
      "default": 0.5,
      "min": 0.01,
      "max": 1,
      "step": 0.05
    },
    {
      "key": "split",
      "label": "分离粘连对象 / Split touching",
      "type": "check",
      "default": false
    },
    {
      "key": "sep",
      "label": "种子最小间距(px) / Minimum peak spacing",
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

function run(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,R=input.pixels[p.r],G=input.pixels[p.g];if(p.r===p.g||!R||!G||R.length!==n||G.length!==n)throw Error("Two distinct channels required");if(![p.rt,p.gt,p.overlap,p.min,p.max].every(Number.isFinite)||p.rt<0||p.gt<0||!Number.isInteger(p.min)||!Number.isInteger(p.max)||!(p.overlap>0&&p.overlap<=1&&p.min>=1&&p.max>=p.min))throw Error("Invalid parameters");const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],objects=[],rgb=new Uint8Array(n*3),masks=Array.from({length:3},()=>new Uint8Array(n*3));for(const r of regs){const m=new Uint8Array(n);for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n ){if(!Number.isFinite(R[i])||!Number.isFinite(G[i]))throw Error("Nonfinite raw pixel");if(R[i]>p.rt)m[i]=1;}let dual=0,red=0,amb=0,rejected=0;for(let i=0;i<n;i++){if(!m[i])continue;const q=[i];m[i]=0;let g=0;for(let k=0;k<q.length;k++){const j=q[k],x=j%w,y=Math.floor(j/w);if(G[j]>p.gt)g++;for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx>=0&&xx<w&&yy>=0&&yy<h&&m[z]){m[z]=0;q.push(z);}}}for(const piece of (p.split?wsSplit(q,w,h,p.sep):[q])){if(piece.length<p.min||piece.length>p.max){rejected++;continue;}const gg=piece.reduce((s,j)=>s+(G[j]>p.gt?1:0),0);const f=gg/piece.length,kind=f>=p.overlap?"dual":gg===0?"red-only":"ambiguous";if(kind==="dual")dual++;else if(kind==="red-only")red++;else amb++;objects.push([r.name,piece.length,f,kind]);for(const j of piece){masks[kind==="dual"?0:kind==="red-only"?1:2].fill(255,j*3,j*3+3);rgb[j*3]=255;rgb[j*3+1]=kind==="dual"?255:kind==="ambiguous"?100:0;}}}rows.push([r.name,dual,red,amb,rejected,dual+red?red/(dual+red):NaN]);}return {notes:["静态斑点不是自噬通量证明 / Static puncta do not establish flux. Green-only puncta not counted; class masks union across ROIs; rejected objects not included.","分水岭仅为可选候选分离；阈值、种子间距和通道配准需验证 / Optional touching-puncta split; calibrate thresholds and overlap."],tables:[{name:"LC3 summary / 汇总",columns:["ROI","dual_candidates","red_only_candidates","ambiguous","rejected","red_only_fraction_classified"],rows},{name:"Objects / 对象",columns:["ROI","area_px2","green_overlap_fraction","class"],rows:objects}],images:[{name:"Candidate classes / 分类",width:w,height:h,data:rgb},...masks.map((data,i)=>({name:["Dual candidate binary mask","Red-only candidate binary mask","Ambiguous candidate binary mask"][i],width:w,height:h,data}))]};}
function oldCheck(){const r=run({image:{width:5,height:1},pixels:[Uint8Array.from([10,0,10,0,10]),Uint8Array.from([10,0,0,0,10])],regions:[],params:{r:0,g:1,rt:5,gt:5,min:1,max:5,overlap:.5}}).tables[0].rows[0];const w=17,h=11,R=new Uint8Array(w*h),G=new Uint8Array(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)if((x-5)**2+(y-5)**2<=16||(x-11)**2+(y-5)**2<=16)R[y*w+x]=10;const obj={image:{width:w,height:h},pixels:[R,G],regions:[],params:{r:0,g:1,rt:5,gt:5,min:1,max:1000,overlap:.5,sep:4}};const a=run({...obj,params:{...obj.params,split:true}}).tables[0].rows[0],b=run({...obj,params:{...obj.params,split:false}}).tables[0].rows[0];return [{name:"touching red puncta split",got:a[2],expected:2,tolerance:0},{name:"touching red puncta unsplit",got:b[2],expected:1,tolerance:0},{name:"dual",got:r[1],expected:2,tolerance:0},{name:"red only",got:r[2],expected:1,tolerance:0},{name:"fraction",got:r[5],expected:1/3,tolerance:1e-9}];}
function check(){const f={image:{width:7,height:1},pixels:[Float64Array.from([10,10,10,0,10,0,10]),Float64Array.from([10,0,0,0,10,0,0])],regions:[],params:{r:0,g:1,rt:5,gt:5,min:1,max:7,overlap:.5}},o=run(f),count=i=>o.images[i].data.reduce((s,x)=>s+(x===255),0)/3;let rejected=0;try{run({...f,pixels:[f.pixels[0],Float64Array.from([NaN,0,0,0,10,0,0])]})}catch(e){rejected=1}return oldCheck().concat(splitChecks(),[{name:"dual mask",got:count(1),expected:1,tolerance:0},{name:"red-only mask",got:count(2),expected:1,tolerance:0},{name:"ambiguous mask",got:count(3),expected:3,tolerance:0},{name:"nonfinite rejected",got:rejected,expected:1,tolerance:0}])}

