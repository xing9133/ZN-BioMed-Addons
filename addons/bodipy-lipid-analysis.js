/* ZN-ADDON
{
  "id": "biomed-bodipy",
  "name": "BODIPY脂质负荷与脂滴分析 / BODIPY Lipid Analysis",
  "version": "0.4.1",
  "api": 1,
  "purpose": "Measure BODIPY fluorescence intensity and positive area; optionally describe isolated droplets or connected lipid clusters. BODIPY荧光强度、阳性面积及可选脂滴/聚集区域分析。",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "keywords": [
    "BODIPY",
    "lipid",
    "droplets",
    "fluorescence",
    "intensity",
    "脂滴",
    "脂质负荷",
    "荧光强度"
  ],
  "references": [
    "Otsu N (1979) IEEE Trans Syst Man Cybern 9:62-66. doi:10.1109/TSMC.1979.4310076"
  ],
  "method": [
    "Measure native raw intensity within each non-background ROI (or the complete image). 在原始像素单位下测量。",
    "Threshold by fixed raw value or per-ROI Otsu. Use connected components only for object-mode summaries. 固定阈值或Otsu，颗粒计数仅为可选指标。",
    "Corrected MFI = raw mean - background; corrected integrated density = raw sum - background x pixel count. 不截断负的背景校正结果。",
    "Connected BODIPY areas are candidates, not verified individual lipid droplets. 粘连或成片阳性不能解释为真实脂滴数量。",
    "Optional component-cropped distance marker flooding; one seed per regional maximum plateau, fixed spacing, exact area conservation."
  ],
  "tested": "Known-answer and independent NumPy/SciPy numerical checks; real-image arithmetic exercised on a rendered RGB preview, no manual biological ground truth.",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 0
  },
  "inputs": [
    {
      "key": "ch",
      "label": "BODIPY通道 / Signal channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "mode",
      "label": "分析模式 / Analysis mode",
      "type": "choice",
      "options": [
        "Lipid load / 脂质负荷",
        "Droplets / 独立脂滴",
        "Clusters / 聚集区域"
      ],
      "default": "Lipid load / 脂质负荷"
    },
    {
      "key": "tm",
      "label": "阈值方式 / Threshold",
      "type": "choice",
      "options": [
        "Fixed raw / 固定原始阈值",
        "Otsu per ROI / 每ROI自动"
      ],
      "default": "Otsu per ROI / 每ROI自动"
    },
    {
      "key": "th",
      "label": "原始阈值 / Raw threshold",
      "type": "number",
      "default": 100,
      "min": 0,
      "step": 1,
      "when": {
        "key": "tm",
        "is": "Fixed raw / 固定原始阈值"
      }
    },
    {
      "key": "bgm",
      "label": "背景方式 / Background",
      "type": "choice",
      "options": [
        "Background ROIs / 背景ROI",
        "Typed raw / 输入原始值",
        "Darkest 2% / 最暗2%",
        "None / 不扣除"
      ],
      "default": "Darkest 2% / 最暗2%"
    },
    {
      "key": "bg",
      "label": "背景原始值 / Raw background",
      "type": "number",
      "default": 0,
      "min": 0,
      "step": 1,
      "when": {
        "key": "bgm",
        "is": "Typed raw / 输入原始值"
      }
    },
    {
      "key": "min",
      "label": "最小连通面积(px²) / Minimum area",
      "type": "number",
      "default": 3,
      "min": 1,
      "step": 1
    },
    {
      "key": "max",
      "label": "最大独立脂滴面积(px²) / Maximum droplet area",
      "type": "number",
      "default": 3000,
      "min": 1,
      "step": 1,
      "when": {
        "key": "mode",
        "is": "Droplets / 独立脂滴"
      }
    },
    {
      "key": "edge",
      "label": "排除触边对象 / Exclude edge objects",
      "type": "check",
      "default": false
    },
    {
      "key": "ceiling",
      "label": "探测器饱和值(0=未知) / Detector ceiling",
      "type": "number",
      "default": 0,
      "min": 0,
      "step": 1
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
function percentile(a,q){const v=Array.from(a).sort((x,y)=>x-y);if(!v.length)return NaN;const t=(v.length-1)*q,k=Math.floor(t);return v[k]+(v[Math.min(k+1,v.length-1)]-v[k])*(t-k);}
function otsu(v){let lo=Infinity,hi=-Infinity;for(const x of v){if(x<lo)lo=x;if(x>hi)hi=x;}if(!(hi>lo))return NaN;const n=256,h=new Float64Array(n),step=(hi-lo)/n;for(const x of v)h[Math.min(255,Math.floor((x-lo)/step))]++;let total=0;for(let i=0;i<n;i++)total+=h[i]*(lo+(i+.5)*step);let left=0,sum=0,best=-1,at=0;for(let i=0;i<n-1;i++){left+=h[i];sum+=h[i]*(lo+(i+.5)*step);const right=v.length-left;if(!left||!right)continue;const d=left*right*(sum/left-(total-sum)/right)**2;if(d>best){best=d;at=i;}}return lo+(at+1)*step;}
function components(mask,eligible,w,h){const visited=new Uint8Array(w*h),items=[];for(let i=0;i<mask.length;i++){if(!mask[i]||visited[i])continue;const px=[],stack=[i];visited[i]=1;let edge=false;while(stack.length){const k=stack.pop(),x=k%w,y=(k-x)/w;px.push(k);if(x===0||y===0||x===w-1||y===h-1)edge=true;for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){if(!dx&&!dy)continue;const xx=x+dx,yy=y+dy;if(xx<0||yy<0||xx>=w||yy>=h)continue;const j=yy*w+xx;if(!eligible[j])edge=true;if(mask[j]&&!visited[j]){visited[j]=1;stack.push(j);}}}items.push({px,edge});}return items;}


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
  const w=input.image.width,h=input.image.height,n=w*h,p=input.params,P=input.pixels[p.ch];
  if(!P||P.length!==n)throw Error("请选择有效的二维BODIPY原始通道 / Select a 2D signal channel.");
  if(!(Number.isFinite(p.min)&&p.min>=1&&Math.floor(p.min)===p.min))throw Error("最小面积必须为正整数");
  if(p.mode.indexOf("Droplets")===0&&(!(p.max>=p.min)||Math.floor(p.max)!==p.max))throw Error("最大脂滴面积必须不小于最小面积");
  const analysis=input.regions.filter(r=>!r.background),regions=analysis.length?analysis:[{name:"Whole image / 全图",pixels:Array.from({length:n},(_,i)=>i)}];
  const bgr=Array.from(new Set(input.regions.filter(r=>r.background).flatMap(r=>Array.from(r.pixels)).filter(i=>Number.isInteger(i)&&i>=0&&i<n))),vals=[];
  if(p.bgm.indexOf("Background ROIs")===0&&bgr.length===0)throw Error("请先绘制并勾选背景ROI，或切换背景方式 / Draw a background ROI or change background mode.");
  if(p.bgm.indexOf("Background ROIs")===0)for(const i of bgr)if(i>=0&&i<n)vals.push(P[i]);
  const allbg=p.bgm.indexOf("Background ROIs")===0?vals.reduce((a,b)=>a+b,0)/vals.length:
    p.bgm.indexOf("Typed")===0?p.bg:p.bgm.indexOf("None")===0?0:NaN;
  if(p.bgm.indexOf("Darkest")!==0&&(!Number.isFinite(allbg)||allbg<0))throw Error("Invalid explicit background / 显式背景无效");
  const global=new Uint8Array(n),labels=new Uint8Array(n),rows=[],objects=[],used=[],notes=[
    "荧光强度使用原始像素；可视化仅供分割检查 / Raw source intensities, display only for QC.",
    "阳性Mask仅由阈值定义，面积过滤仅用于对象统计；背景校正结果不裁剪至零 / Background-corrected values are not clipped.",
    "粘连区域不是经过验证的独立脂滴；可选分水岭结果为候选而非真实颗粒 / Connected areas are not necessarily individual droplets.",
    "不同组比较前应固定采集条件和阈值，并检查饱和、背景及分割准确性 / Fix acquisition and segmentation settings across groups."
  ];
  const um=input.image.pixelSizeUm,scale=um&&um.length===2&&um.every(v=>Number.isFinite(v)&&v>0)?um[0]*um[1]:NaN;
  let posAny=0,objectId=0;
  for(const r of regions){
    const eligible=new Uint8Array(n),ids=[];for(const i of r.pixels){if(Number.isInteger(i)&&i>=0&&i<n&&!eligible[i]){eligible[i]=1;ids.push(i);}}
    if(!ids.length)continue;
    const raw=ids.map(i=>P[i]);if(raw.some(v=>!Number.isFinite(v)))throw Error("Nonfinite raw pixel");const bg=Number.isFinite(allbg)?allbg:percentile(raw,.02),th=p.tm.indexOf("Fixed")===0?p.th:otsu(raw);
    if(!Number.isFinite(bg)||!Number.isFinite(th)||bg<0||th<0)throw Error("阈值或背景无效 / Invalid threshold/background.");
    const candidate=new Uint8Array(n);for(const i of ids)if(p.tm.indexOf("Fixed")===0?P[i]>th:P[i]>=th)candidate[i]=1;
    const cc=components(candidate,eligible,w,h),accepted=[];
    for(const obj of cc){const subs=p.split&&p.mode.indexOf("Droplets")===0?wsSplit(obj.px,w,h,p.sep):[obj.px];for(const px of subs)if(px.length>=p.min&&(!p.edge||!obj.edge)&& (p.mode.indexOf("Droplets")!==0||px.length<=p.max))accepted.push({px,edge:obj.edge});}
    let positiveCount=0,posRaw=0;for(const i of ids)if(candidate[i]){positiveCount++;posRaw+=P[i];global[i]=1;}for(const obj of accepted){let s=0,cx=0,cy=0;for(const i of obj.px){s+=P[i];cx+=i%w+.5;cy+=Math.floor(i/w)+.5;global[i]=1;labels[i]=1+(objectId%3);}if(p.mode.indexOf("Lipid")!==0){objectId++;objects.push([r.name,objectId,obj.px.length,Number.isFinite(scale)?obj.px.length*scale:NaN,cx/obj.px.length,cy/obj.px.length,s/obj.px.length,bg,s/obj.px.length-bg,obj.edge?"yes":"no"]);}}
    const area=ids.length,sum=raw.reduce((a,b)=>a+b,0),sat=Number(p.ceiling)||0;
    const satPct=sat>0?100*raw.filter(v=>v>=sat).length/area:NaN;
    rows.push([r.name,area,positiveCount,100*positiveCount/area,Number.isFinite(scale)?positiveCount*scale:NaN,sum/area,sum/area-bg,sum-area*bg,positiveCount?posRaw/positiveCount:NaN,positiveCount?posRaw/positiveCount-bg:NaN,posRaw-positiveCount*bg,p.mode.indexOf("Lipid")===0?NaN:accepted.length,th,bg,satPct,cc.length,positiveCount?cc.reduce((v,x)=>Math.max(v,x.px.length),0)/positiveCount:NaN]);
    used.push({name:r.name+" threshold (raw)",value:th},{name:r.name+" background (raw)",value:bg});posAny+=positiveCount;
  }
  notes.push("饱和比例仅在输入已知探测器饱和值时计算 / Saturation requires a known detector ceiling. Auto Otsu is for preview; calibrate a fixed threshold for group comparison. Largest-region fraction is descriptive, not proof of diffuse lipid. Object mode: alternating accepted colors, orange rejected; lipid-load mode retains all positive pixels.");
  if(!rows.length)throw Error("没有有效分析区域 / No eligible region.");
  if(p.mode.indexOf("Lipid")===0)notes.push("脂质负荷模式不输出脂滴颗粒计数 / Lipid-load mode does not claim individual droplet counts.");
  if(p.mode.indexOf("Clusters")===0)notes.push("连接域为荧光聚集候选区域，不能视为真实脂滴数量 / Cluster count is a connected-region count only.");
  let max=1;for(const v of P)if(Number.isFinite(v)&&v>max)max=v;const disp=new Uint8Array(n*3);
  for(let i=0;i<n;i++){const g=Math.max(0,Math.min(220,Math.round(P[i]/max*220))),k=i*3;if(global[i]&&p.mode.indexOf("Lipid")!==0){const col=labels[i]===1?[0,230,0]:labels[i]===2?[80,150,255]:labels[i]===3?[240,80,240]:[255,150,0];disp.set(col,k)}else{disp[k]=global[i]?255:g;disp[k+1]=global[i]?190:g;disp[k+2]=global[i]?20:g;}}
  const binary=new Uint8Array(n*3);for(let i=0;i<n;i++)if(global[i])binary.fill(255,i*3,i*3+3);
  return {used,notes,tables:[
    {name:"BODIPY汇总 / BODIPY summary",columns:["ROI","ROI_area_px2","positive_area_px2","positive_area_percent","positive_area_um2","field_MFI_raw","field_MFI_bg_corrected","field_integrated_bg_corrected","positive_MFI_raw","positive_MFI_bg_corrected","positive_integrated_bg_corrected","connected_region_candidates","threshold_raw","background_raw","saturated_percent","raw_connected_regions","largest_region_fraction_positive"],rows},
    ...(p.mode.indexOf("Lipid")===0?[]:[{name:"候选区域 / Candidate objects",columns:["ROI","object_id","area_px2","area_um2","centroid_x_px","centroid_y_px","MFI_raw","background_raw","MFI_corrected","touches_boundary"],rows:objects}])
  ],images:[{name:"BODIPY阳性Mask检查 / Segmentation overlay",width:w,height:h,data:disp},{name:"二值阳性掩膜 / Binary positive mask",width:w,height:h,data:binary}]};
}
function oldCheck(){
  const im=Uint8Array.from([0,0,0,0,0,10,10,0,0,0,0,0,0,0,0,0]);
  const sample={image:{width:4,height:4,pixelSizeUm:[.5,.5]},pixels:[im],regions:[],params:{ch:0,mode:"Lipid load / 脂质负荷",tm:"Fixed raw / 固定原始阈值",th:5,bgm:"None / 不扣除",bg:0,min:1,max:10,edge:false}};
  const a=run(sample).tables[0].rows[0];const b=run({...sample,params:{...sample.params,bgm:"Typed raw / 输入原始值",bg:2}}).tables[0].rows[0];
  const d=run({...sample,params:{...sample.params,mode:"Droplets / 独立脂滴",min:3,max:10,edge:true,ceiling:10}}).tables[0].rows[0];
  const w=17,h=11,v=new Uint8Array(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)if((x-5)**2+(y-5)**2<=16||(x-11)**2+(y-5)**2<=16)v[y*w+x]=10;const z=run({image:{width:w,height:h},pixels:[v],regions:[],params:{...sample.params,mode:"Droplets / 独立脂滴",min:1,max:1000,sep:4,split:true}}).tables[0].rows[0];const z0=run({image:{width:w,height:h},pixels:[v],regions:[],params:{...sample.params,mode:"Droplets / 独立脂滴",min:1,max:1000,sep:4,split:false}}).tables[0].rows[0];return [{name:"touching discs separated",got:z[11],expected:2,tolerance:0},{name:"touching discs unsplit",got:z0[11],expected:1,tolerance:0},{name:"burden unchanged by split",got:z[2],expected:z0[2],tolerance:0},{name:"burden independent of object exclusion",got:d[2],expected:2,tolerance:0},{name:"excluded objects",got:d[11],expected:0,tolerance:0},{name:"explicit saturation",got:d[14],expected:12.5,tolerance:0},{name:"positive area",got:a[2],expected:2,tolerance:0},{name:"positive fraction (%)",got:a[3],expected:12.5,tolerance:1e-9},{name:"positive mean",got:a[8],expected:10,tolerance:1e-9},{name:"corrected field integral",got:b[7],expected:-12,tolerance:1e-9},{name:"calibrated area (um2)",got:a[4],expected:.5,tolerance:1e-9}];
}
function check(){const p={ch:0,mode:'Lipid load / 脂质负荷',tm:'Fixed raw / 固定原始阈值',th:5,bgm:'None / 不扣除',bg:0,min:1,max:100,edge:false},f={image:{width:5,height:1},pixels:[Float64Array.from([10,10,0,10,0])],regions:[],params:p},a=run(f).tables[0].rows[0];let bad=0;try{run({...f,pixels:[Float64Array.from([NaN,10,0,10,0])],regions:[{name:'bg',background:true,pixels:[0]},{name:'roi',pixels:[1,2,3,4]}],params:{...p,bgm:'Background ROIs / 背景ROI'}})}catch(e){bad=1}const b=run(f).images[1].data;return oldCheck().concat(splitChecks(),[{name:'binary positive mask white triplets',got:b.reduce((s,x)=>s+Number(x===255),0),expected:9,tolerance:0},{name:'largest fraction',got:a[16],expected:2/3,tolerance:1e-9},{name:'nonfinite background rejected',got:bad,expected:1,tolerance:0}])}

