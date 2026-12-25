/* ZN-ADDON
{
  "id": "biomed-bodipy",
  "name": "BODIPY脂质负荷与脂滴分析 / BODIPY Lipid Analysis",
  "version": "0.2.0",
  "api": 1,
  "purpose": "Measure BODIPY fluorescence intensity and positive area; optionally describe isolated droplets or connected lipid clusters. BODIPY荧光强度、阳性面积及可选脂滴/聚集区域分析。",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "keywords": ["BODIPY", "lipid", "droplets", "fluorescence", "intensity", "脂滴", "脂质负荷", "荧光强度"],
  "references": [
    "Otsu N (1979) IEEE Trans Syst Man Cybern 9:62-66. doi:10.1109/TSMC.1979.4310076"
  ],
  "method": [
    "Measure native raw intensity within each non-background ROI (or the complete image). 在原始像素单位下测量。",
    "Threshold by fixed raw value or per-ROI Otsu. Use connected components only for object-mode summaries. 固定阈值或Otsu，颗粒计数仅为可选指标。",
    "Corrected MFI = raw mean - background; corrected integrated density = raw sum - background x pixel count. 不截断负的背景校正结果。",
    "Connected BODIPY areas are candidates, not verified individual lipid droplets. 粘连或成片阳性不能解释为真实脂滴数量。"
  ],
  "tested": "Hand-computed synthetic examples via check(); no independent real-image validation yet",
  "needs": {"pixels": "frame", "channels": 1, "regions": 0},
  "inputs": [
    {"key":"ch","label":"BODIPY通道 / Signal channel","type":"channel","default":0},
    {"key":"mode","label":"分析模式 / Analysis mode","type":"choice","options":["Lipid load / 脂质负荷","Droplets / 独立脂滴","Clusters / 聚集区域"],"default":"Lipid load / 脂质负荷"},
    {"key":"tm","label":"阈值方式 / Threshold","type":"choice","options":["Fixed raw / 固定原始阈值","Otsu per ROI / 每ROI自动"],"default":"Otsu per ROI / 每ROI自动"},
    {"key":"th","label":"原始阈值 / Raw threshold","type":"number","default":100,"min":0,"step":1,"when":{"key":"tm","is":"Fixed raw / 固定原始阈值"}},
    {"key":"bgm","label":"背景方式 / Background","type":"choice","options":["Background ROIs / 背景ROI","Typed raw / 输入原始值","Darkest 2% / 最暗2%","None / 不扣除"],"default":"Darkest 2% / 最暗2%"},
    {"key":"bg","label":"背景原始值 / Raw background","type":"number","default":0,"min":0,"step":1,"when":{"key":"bgm","is":"Typed raw / 输入原始值"}},
    {"key":"min","label":"最小连通面积(px²) / Minimum area","type":"number","default":3,"min":1,"step":1},
    {"key":"max","label":"最大独立脂滴面积(px²) / Maximum droplet area","type":"number","default":3000,"min":1,"step":1,"when":{"key":"mode","is":"Droplets / 独立脂滴"}},
    {"key":"edge","label":"排除触边对象 / Exclude edge objects","type":"check","default":false},
    {"key":"ceiling","label":"探测器饱和值(0=未知) / Detector ceiling","type":"number","default":0,"min":0,"step":1}
  ]
}
*/
function percentile(a,q){const v=Array.from(a).sort((x,y)=>x-y);if(!v.length)return NaN;const t=(v.length-1)*q,k=Math.floor(t);return v[k]+(v[Math.min(k+1,v.length-1)]-v[k])*(t-k);}
function otsu(v){let lo=Infinity,hi=-Infinity;for(const x of v){if(x<lo)lo=x;if(x>hi)hi=x;}if(!(hi>lo))return lo;const n=256,h=new Float64Array(n),step=(hi-lo)/n;for(const x of v)h[Math.min(255,Math.floor((x-lo)/step))]++;let total=0;for(let i=0;i<n;i++)total+=h[i]*(lo+(i+.5)*step);let left=0,sum=0,best=-1,at=0;for(let i=0;i<n-1;i++){left+=h[i];sum+=h[i]*(lo+(i+.5)*step);const right=v.length-left;if(!left||!right)continue;const d=left*right*(sum/left-(total-sum)/right)**2;if(d>best){best=d;at=i;}}return lo+(at+.5)*step;}
function components(mask,eligible,w,h){const visited=new Uint8Array(w*h),items=[];for(let i=0;i<mask.length;i++){if(!mask[i]||visited[i])continue;const px=[],stack=[i];visited[i]=1;let edge=false;while(stack.length){const k=stack.pop(),x=k%w,y=(k-x)/w;px.push(k);if(x===0||y===0||x===w-1||y===h-1)edge=true;for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){if(!dx&&!dy)continue;const xx=x+dx,yy=y+dy;if(xx<0||yy<0||xx>=w||yy>=h)continue;const j=yy*w+xx;if(!eligible[j])edge=true;if(mask[j]&&!visited[j]){visited[j]=1;stack.push(j);}}}items.push({px,edge});}return items;}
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
  const global=new Uint8Array(n),rows=[],objects=[],used=[],notes=[
    "荧光强度使用原始像素；可视化仅供分割检查 / Raw source intensities, display only for QC.",
    "阳性Mask仅由阈值定义，面积过滤仅用于对象统计；背景校正结果不裁剪至零 / Background-corrected values are not clipped.",
    "粘连区域不是经过验证的独立脂滴；本插件不进行不可靠的强制拆分 / Connected areas are not necessarily individual droplets.",
    "不同组比较前应固定采集条件和阈值，并检查饱和、背景及分割准确性 / Fix acquisition and segmentation settings across groups."
  ];
  const um=input.image.pixelSizeUm,scale=um&&um.length===2&&um.every(v=>Number.isFinite(v)&&v>0)?um[0]*um[1]:NaN;
  let posAny=0,objectId=0;
  for(const r of regions){
    const eligible=new Uint8Array(n),ids=[];for(const i of r.pixels){if(Number.isInteger(i)&&i>=0&&i<n&&!eligible[i]){eligible[i]=1;ids.push(i);}}
    if(!ids.length)continue;
    const raw=ids.map(i=>P[i]),bg=Number.isFinite(allbg)?allbg:percentile(raw,.02),th=p.tm.indexOf("Fixed")===0?p.th:otsu(raw);
    if(!Number.isFinite(bg)||!Number.isFinite(th)||bg<0||th<0)throw Error("阈值或背景无效 / Invalid threshold/background.");
    const candidate=new Uint8Array(n);for(const i of ids)if(P[i]>th)candidate[i]=1;
    const cc=components(candidate,eligible,w,h),accepted=[];
    for(const obj of cc)if(obj.px.length>=p.min&&(!p.edge||!obj.edge)&& (p.mode.indexOf("Droplets")!==0||obj.px.length<=p.max))accepted.push(obj);
    let positiveCount=0,posRaw=0;for(const i of ids)if(candidate[i]){positiveCount++;posRaw+=P[i];global[i]=1;}for(const obj of accepted){let s=0,cx=0,cy=0;for(const i of obj.px){s+=P[i];cx+=i%w+.5;cy+=Math.floor(i/w)+.5;global[i]=1;}if(p.mode.indexOf("Lipid")!==0){objectId++;objects.push([r.name,objectId,obj.px.length,Number.isFinite(scale)?obj.px.length*scale:NaN,cx/obj.px.length,cy/obj.px.length,s/obj.px.length,bg,s/obj.px.length-bg,obj.edge?"yes":"no"]);}}
    const area=ids.length,sum=raw.reduce((a,b)=>a+b,0),sat=Number(p.ceiling)||0;
    const satPct=sat>0?100*raw.filter(v=>v>=sat).length/area:NaN;
    rows.push([r.name,area,positiveCount,100*positiveCount/area,Number.isFinite(scale)?positiveCount*scale:NaN,sum/area,sum/area-bg,sum-area*bg,positiveCount?posRaw/positiveCount:NaN,positiveCount?posRaw/positiveCount-bg:NaN,posRaw-positiveCount*bg,p.mode.indexOf("Lipid")===0?NaN:accepted.length,th,bg,satPct]);
    used.push({name:r.name+" threshold (raw)",value:th},{name:r.name+" background (raw)",value:bg});posAny+=positiveCount;
  }
  notes.push("饱和比例仅在输入已知探测器饱和值时计算 / Saturation requires a known detector ceiling. Auto Otsu is for preview; calibrate a fixed threshold for group comparison.");
  if(!rows.length)throw Error("没有有效分析区域 / No eligible region.");
  if(p.mode.indexOf("Lipid")===0)notes.push("脂质负荷模式不输出脂滴颗粒计数 / Lipid-load mode does not claim individual droplet counts.");
  if(p.mode.indexOf("Clusters")===0)notes.push("连接域为荧光聚集候选区域，不能视为真实脂滴数量 / Cluster count is a connected-region count only.");
  let max=1;for(const v of P)if(Number.isFinite(v)&&v>max)max=v;const disp=new Uint8Array(n*3);
  for(let i=0;i<n;i++){const g=Math.max(0,Math.min(220,Math.round(P[i]/max*220))),k=i*3;disp[k]=global[i]?255:g;disp[k+1]=global[i]?190:g;disp[k+2]=global[i]?20:g;}
  return {used,notes,tables:[
    {name:"BODIPY汇总 / BODIPY summary",columns:["ROI","ROI_area_px2","positive_area_px2","positive_area_percent","positive_area_um2","field_MFI_raw","field_MFI_bg_corrected","field_integrated_bg_corrected","positive_MFI_raw","positive_MFI_bg_corrected","positive_integrated_bg_corrected","connected_region_candidates","threshold_raw","background_raw","saturated_percent"],rows},
    ...(p.mode.indexOf("Lipid")===0?[]:[{name:"候选区域 / Candidate objects",columns:["ROI","object_id","area_px2","area_um2","centroid_x_px","centroid_y_px","MFI_raw","background_raw","MFI_corrected","touches_boundary"],rows:objects}])
  ],images:[{name:"BODIPY阳性Mask检查 / Segmentation overlay",width:w,height:h,data:disp}]};
}
function check(){
  const im=Uint8Array.from([0,0,0,0,0,10,10,0,0,0,0,0,0,0,0,0]);
  const sample={image:{width:4,height:4,pixelSizeUm:[.5,.5]},pixels:[im],regions:[],params:{ch:0,mode:"Lipid load / 脂质负荷",tm:"Fixed raw / 固定原始阈值",th:5,bgm:"None / 不扣除",bg:0,min:1,max:10,edge:false}};
  const a=run(sample).tables[0].rows[0];const b=run({...sample,params:{...sample.params,bgm:"Typed raw / 输入原始值",bg:2}}).tables[0].rows[0];
  const d=run({...sample,params:{...sample.params,mode:"Droplets / 独立脂滴",min:3,max:10,edge:true,ceiling:10}}).tables[0].rows[0];
  return [{name:"burden independent of object exclusion",got:d[2],expected:2,tolerance:0},{name:"excluded objects",got:d[11],expected:0,tolerance:0},{name:"explicit saturation",got:d[14],expected:12.5,tolerance:0},{name:"positive area",got:a[2],expected:2,tolerance:0},{name:"positive fraction (%)",got:a[3],expected:12.5,tolerance:1e-9},{name:"positive mean",got:a[8],expected:10,tolerance:1e-9},{name:"corrected field integral",got:b[7],expected:-12,tolerance:1e-9},{name:"calibrated area (um2)",got:a[4],expected:.5,tolerance:1e-9}];
}