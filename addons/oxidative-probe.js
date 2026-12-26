/* ZN-ADDON
{
  "id": "biomed-oxidative-probe",
  "name": "ROS与MitoSOX荧光 / Oxidative probe fluorescence",
  "version": "0.1.1",
  "api": 1,
  "purpose": "Relative raw fluorescence of DCF or MitoSOX probe; not specific ROS concentration.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "keywords": [
    "ROS",
    "MitoSOX",
    "DCFH-DA",
    "氧化应激"
  ],
  "references": [
    "Otsu N (1979) IEEE Trans Syst Man Cybern 9:62-66. doi:10.1109/TSMC.1979.4310076"
  ],
  "method": [
    "Quantify native raw pixel fluorescence within each analysis region (or entire image). 原始荧光像素定量。",
    "Positive mask: signal > raw fixed threshold, or Otsu threshold per region. 阳性区域使用固定或Otsu阈值。",
    "Corrected MFI = raw MFI - background; corrected IntDen = sum(raw) - pixel count x background. 背景扣除后保留符号。",
    "Probe fluorescence is not a specific ROS concentration."
  ],
  "tested": "Hand-calculated synthetic examples in check(); independent microscopy validation pending",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 0
  },
  "inputs": [
    {
      "key": "ch",
      "label": "探针通道 / Probe channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "method",
      "label": "阈值方式 / Threshold",
      "type": "choice",
      "options": [
        "Fixed raw / 固定原始阈值",
        "Otsu per ROI / 每ROI自动"
      ],
      "default": "Otsu per ROI / 每ROI自动"
    },
    {
      "key": "threshold",
      "label": "原始阈值 / Raw threshold",
      "type": "number",
      "default": 100,
      "min": 0,
      "step": 1,
      "when": {
        "key": "method",
        "is": "Fixed raw / 固定原始阈值"
      }
    },
    {
      "key": "backgroundMode",
      "label": "背景 / Background",
      "type": "choice",
      "options": [
        "2nd percentile / 第2百分位",
        "Background ROIs / 背景ROI",
        "Typed raw / 输入值",
        "None / 无"
      ],
      "default": "2nd percentile / 第2百分位"
    },
    {
      "key": "background",
      "label": "背景原始值 / Raw background",
      "type": "number",
      "default": 0,
      "min": 0,
      "step": 1,
      "when": {
        "key": "backgroundMode",
        "is": "Typed raw / 输入值"
      }
    },
    {
      "key": "ceiling",
      "label": "探测器饱和值(0=未知) / Detector ceiling",
      "type": "number",
      "default": 0,
      "min": 0,
      "step": 1
    }
  ]
}
*/
function pct(a,q){const v=Array.from(a).sort((x,y)=>x-y);if(!v.length)return NaN;const x=(v.length-1)*q,k=Math.floor(x);return v[k]+(v[Math.min(v.length-1,k+1)]-v[k])*(x-k);}
function otsu(v){let lo=Infinity,hi=-Infinity;for(const x of v){if(x<lo)lo=x;if(x>hi)hi=x;}if(!(hi>lo))return lo;const h=new Float64Array(256),step=(hi-lo)/256;for(const x of v)h[Math.min(255,Math.floor((x-lo)/step))]++;let total=0;for(let k=0;k<256;k++)total+=h[k]*(lo+(k+.5)*step);let weight=0,sum=0,best=-1,bk=0;for(let k=0;k<255;k++){weight+=h[k];sum+=h[k]*(lo+(k+.5)*step);if(!weight||weight===v.length)continue;const v2=weight*(v.length-weight)*(sum/weight-(total-sum)/(v.length-weight))**2;if(v2>best){best=v2;bk=k;}}return lo+(bk+.5)*step;}
function run(input){
  const w=input.image.width,h=input.image.height,n=w*h,p=input.params,P=input.pixels[p.ch];
  if(!P||P.length!==n)throw Error("需要有效单平面Probe通道 / Valid 2D channel required.");
  const ana=input.regions.filter(r=>!r.background),regs=ana.length?ana:[{name:"Whole image / 全图",pixels:Array.from({length:n},(_,i)=>i)}];
  const bgids=Array.from(new Set(input.regions.filter(r=>r.background).flatMap(r=>Array.from(r.pixels)))),bgPixels=bgids.filter(i=>Number.isInteger(i)&&i>=0&&i<n).map(i=>P[i]);
  if(p.backgroundMode.indexOf("Background ROIs")===0&&!bgPixels.length)throw Error("请绘制背景ROI或更换背景方式 / Draw background ROI or change mode.");
  const bgConst=p.backgroundMode.indexOf("Background ROIs")===0?bgPixels.reduce((a,b)=>a+b,0)/bgPixels.length:
    p.backgroundMode.indexOf("Typed")===0?p.background:p.backgroundMode.indexOf("None")===0?0:NaN;
  if(p.backgroundMode.indexOf("2nd percentile")!==0&&(!Number.isFinite(bgConst)||bgConst<0))throw Error("背景值无效 / Invalid explicit background");
  const result=[],used=[],positive=new Uint8Array(n),ceiling=Number(p.ceiling)||0;let rawMax=1;for(const v of P)if(Number.isFinite(v)&&v>rawMax)rawMax=v;
  const pixelArea=input.image.pixelSizeUm,areaUm2=pixelArea&&pixelArea.length===2&&pixelArea.every(x=>Number.isFinite(x)&&x>0)?pixelArea[0]*pixelArea[1]:NaN;
  for(const r of regs){
    const present=new Uint8Array(n),ids=[];for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n&&!present[i]){present[i]=1;ids.push(i);}
    if(!ids.length)continue;
    const raw=ids.map(i=>P[i]);if(raw.some(v=>!Number.isFinite(v)))throw Error('Nonfinite pixel');const b=Number.isFinite(bgConst)?bgConst:pct(raw,.02),threshold=p.method.indexOf("Fixed")===0?p.threshold:otsu(raw);
    if(!Number.isFinite(b)||!Number.isFinite(threshold)||b<0||threshold<0)throw Error("背景或阈值无效");
    let npos=0,positiveSum=0;for(const i of ids)if(P[i]>threshold){positive[i]=1;npos++;positiveSum+=P[i];}
    const sum=raw.reduce((a,x)=>a+x,0),total=ids.length;
    result.push([r.name,total,npos,100*npos/total,Number.isFinite(areaUm2)?npos*areaUm2:NaN,sum/total,sum/total-b,sum-total*b,npos?positiveSum/npos:NaN,npos?positiveSum/npos-b:NaN,positiveSum-npos*b,ceiling>0?100*raw.filter(v=>v>=ceiling).length/total:NaN,threshold,b]);
    used.push({name:r.name+" raw threshold",value:threshold},{name:r.name+" raw background",value:b});
  }
  if(!result.length)throw Error("无有效分析区域 / No eligible ROI.");
  const rgb=new Uint8Array(n*3);for(let i=0;i<n;i++){const g=Math.max(0,Math.min(220,Math.round(P[i]/rawMax*220))),k=i*3;rgb[k]=positive[i]?255:g;rgb[k+1]=positive[i]?180:g;rgb[k+2]=positive[i]?0:g;}
  return {used,notes:[
    "ROS探针信号受装载、氧化产物及成像影响；MitoSOX荧光不能单独证明线粒体超氧阴离子浓度 / Probe signal is not specific ROS concentration.",
    "视野整体MFI使用所有ROI像素；阳性MFI只计算阈值以上像素 / Field and positive-pixel MFI are distinct.",
    "背景扣除后负值不截断；应固定成像、阈值和对照条件 / No clipping of negative corrected values; standardize acquisition and controls.",
    "饱和比例需要已知探测器饱和值；自动阈值用于预览，组间比较应校准固定阈值 / Saturation requires known detector ceiling; calibrate fixed threshold for comparisons.",
    "弥散信号不进行颗粒计数 / No particle counts from diffuse staining."
  ],tables:[{name:"Probe荧光结果 / Probe fluorescence",columns:["ROI","ROI_area_px2","positive_area_px2","positive_area_percent","positive_area_um2","field_MFI_raw","field_MFI_bg_corrected","field_integrated_bg_corrected","positive_MFI_raw","positive_MFI_bg_corrected","positive_integrated_bg_corrected","saturated_percent","threshold_raw","background_raw"],rows:result}],images:[{name:"Probe阳性区域 / Probe positive-mask overlay",width:w,height:h,data:rgb}]};
}
function check(){
  const input={image:{width:2,height:2,pixelSizeUm:[.5,.5]},pixels:[Uint8Array.from([0,5,10,15])],regions:[],params:{ch:0,method:"Fixed raw / 固定原始阈值",threshold:7,backgroundMode:"Typed raw / 输入值",background:2}};
  const q=run(input).tables[0].rows[0];const s=run({...input,params:{...input.params,ceiling:15}}).tables[0].rows[0];let rejected=0;try{run({...input,pixels:[Float64Array.from([NaN,5,10,15])],regions:[{name:"bg",background:true,pixels:[0]},{name:"sample",background:false,pixels:[1,2,3]}],params:{...input.params,backgroundMode:"Background ROIs / 背景ROI"}})}catch(e){rejected=1}return [{name:"invalid explicit background rejected",got:rejected,expected:1,tolerance:0},{name:"explicit saturation",got:s[11],expected:25,tolerance:0},{name:"field MFI",got:q[5],expected:7.5,tolerance:1e-9},{name:"positive pixels",got:q[2],expected:2,tolerance:0},{name:"positive fraction",got:q[3],expected:50,tolerance:0},{name:"field corrected sum",got:q[7],expected:22,tolerance:0},{name:"positive corrected mean",got:q[9],expected:10.5,tolerance:0}];
}