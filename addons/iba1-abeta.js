/* ZN-ADDON
{
  "id": "biomed-iba1-abeta",
  "name": "IBA1/Aβ空间重叠定量 / IBA1 Amyloid overlap",
  "version": "0.3.0",
  "api": 1,
  "purpose": "Two-dimensional thresholded overlap and raw intensity; not proof of uptake.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Manders et al. J Microsc 1993. doi:10.1111/j.1365-2818.1993.tb03313.x"
  ],
  "method": [
    "Fixed raw thresholds; binary intersection and directional area fractions; raw target intensity inside IBA1 mask.",
    "Exact Euclidean distance to nearest threshold-positive plaque pixel, using calibrated separable squared-distance transform; four distance bands.",
    "Export independent binary IBA1, target and intersection masks for annotation comparison; calibrated areas when available."
  ],
  "tested": "Synthetic known-answer checks only",
  "needs": {
    "pixels": "frame",
    "channels": 2,
    "regions": 0
  },
  "inputs": [
    {
      "key": "a",
      "label": "IBA1通道 / IBA1 channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "b",
      "label": "Aβ通道 / Target channel",
      "type": "channel",
      "default": 1
    },
    {
      "key": "ta",
      "label": "IBA1原始阈值 / Threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "tb",
      "label": "目标原始阈值 / Target threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "bg",
      "label": "目标背景 / Target background",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "radius",
      "label": "距离分层宽度(μm) / Distance bin width",
      "type": "number",
      "default": 10,
      "min": 0.1
    }
  ]
}
*/
function baseRun(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,A=input.pixels[p.a],B=input.pixels[p.b];if(p.a===p.b||!A||!B||A.length!==n||B.length!==n)throw Error("Two distinct channels required");if(![p.ta,p.tb,p.bg].every(x=>Number.isFinite(x)&&x>=0))throw Error("Invalid thresholds");const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],rgb=new Uint8Array(n*3),ma=new Uint8Array(n*3),mb=new Uint8Array(n*3),mc=new Uint8Array(n*3);const um=input.image.pixelSizeUm,scale=um&&um.length===2&&um.every(v=>Number.isFinite(v)&&v>0)?um[0]*um[1]:NaN;for(const r of regs){let a=0,b=0,c=0,s=0,cs=0,total=0;for(const i of new Set(r.pixels)){if(!Number.isInteger(i)||i<0||i>=n)continue;if(!Number.isFinite(A[i])||!Number.isFinite(B[i]))throw Error("Nonfinite pixel");total++;const x=A[i]>p.ta,y=B[i]>p.tb;if(x){a++;s+=B[i]-p.bg;}if(y)b++;if(x&&y){c++;cs+=B[i]-p.bg;}if(x)ma.fill(255,i*3,i*3+3);if(y)mb.fill(255,i*3,i*3+3);if(x&&y)mc.fill(255,i*3,i*3+3);rgb[i*3]=y?255:0;rgb[i*3+1]=x?255:0;}if(total)rows.push([r.name,total,a,b,c,100*b/total,a?100*c/a:NaN,b?100*c/b:NaN,a?s/a:NaN,s,cs,a*scale,b*scale,c*scale]);}return {notes:["二维重叠不证明吞噬或胞内定位 / 2D overlap is not evidence of uptake.","固定阈值须经对照校准 / Calibrate thresholds before comparison."],tables:[{name:"空间重叠 / Overlap",columns:["ROI","pixels","IBA1_pixels","target_pixels","overlap_pixels","target_area_percent","overlap_per_IBA1_percent","overlap_per_target_percent","target_MFI_in_IBA1_corrected","target_integral_in_IBA1_corrected","overlap_integral_corrected","IBA1_area_um2","target_area_um2","overlap_area_um2"],rows}],images:[{name:"IBA1 green / target red",width:w,height:h,data:rgb},{name:"IBA1 binary mask",width:w,height:h,data:ma},{name:"Target binary mask",width:w,height:h,data:mb},{name:"Intersection binary mask",width:w,height:h,data:mc}]};}
function baseCheck(){const r=run({image:{width:2,height:2},pixels:[Uint8Array.from([10,10,0,0]),Uint8Array.from([20,0,20,0])],regions:[],params:{a:0,b:1,ta:5,tb:5,bg:2}}).tables[0].rows[0];return [{name:"intersection",got:r[4],expected:1,tolerance:0},{name:"directional overlap",got:r[6],expected:50,tolerance:0},{name:"corrected MFI",got:r[8],expected:8,tolerance:0}];}
function edt1(a,s){const n=a.length,out=new Float64Array(n),v=new Int32Array(n),z=new Float64Array(n+1);let k=-1;for(let q=0;q<n;q++){if(!Number.isFinite(a[q]))continue;let t=-Infinity;while(k>=0){const j=v[k];t=((a[q]-a[j])/s+(q*q-j*j))/(2*(q-j));if(t>z[k])break;k--;}k++;v[k]=q;z[k]=k===0?-Infinity:t;z[k+1]=Infinity;}if(k<0){out.fill(Infinity);return out;}let j=0;for(let q=0;q<n;q++){while(z[j+1]<q)j++;out[q]=a[v[j]]+s*(q-v[j])**2;}return out;}
function run(input){const out=baseRun(input),p=input.params,w=input.image.width,h=input.image.height,n=w*h,um=input.image.pixelSizeUm;if(!um||um.length!==2||!um.every(x=>Number.isFinite(x)&&x>0)||!(p.radius>0)){out.notes.push("距离分析需要有效空间标定 / Distance requires calibration");return out;}const A=input.pixels[p.a],B=input.pixels[p.b],rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],plaques=[];for(const r of regs){const ids=Array.from(new Set(r.pixels)).filter(i=>Number.isInteger(i)&&i>=0&&i<n),mask=new Uint8Array(n),d=new Float64Array(n);d.fill(Infinity);for(const i of ids)if(B[i]>p.tb){mask[i]=1;d[i]=0;}for(let y=0;y<h;y++)d.set(edt1(d.subarray(y*w,(y+1)*w),um[0]**2),y*w);for(let x=0;x<w;x++){const a=Float64Array.from({length:h},(_,y)=>d[y*w+x]),b=edt1(a,um[1]**2);for(let y=0;y<h;y++)d[y*w+x]=b[y];}const bins=Array.from({length:5},()=>[0,0]);for(const i of ids){const dist=Math.sqrt(d[i]),k=!Number.isFinite(dist)?4:dist===0?0:dist<=p.radius?1:dist<=2*p.radius?2:3;bins[k][0]++;if(A[i]>p.ta)bins[k][1]++;}bins.forEach((b,k)=>rows.push([r.name,["plaque","near","middle","far","no plaque"][k],b[0],b[1],b[0]?100*b[1]/b[0]:NaN,p.radius]));let id=0;for(const i of ids){if(!mask[i])continue;const q=[i];mask[i]=0;let sum=0;for(let j=0;j<q.length;j++){const a=q[j],x=a%w,y=Math.floor(a/w);sum+=B[a];for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,k=yy*w+xx;if(xx>=0&&xx<w&&yy>=0&&yy<h&&mask[k]){mask[k]=0;q.push(k);}}}plaques.push([r.name,++id,q.length,q.length*um[0]*um[1],sum/q.length]);}}out.tables.push({name:"距离分层 / Distance bands",columns:["ROI","band","pixels","IBA1_pixels","IBA1_area_percent","bin_width_um"],rows},{name:"候选斑块 / Plaque candidates",columns:["ROI","id","area_px2","area_um2","raw_MFI"],rows:plaques});out.notes.push("Distance is to positive pixel centers within ROI, not a 3D plaque surface; connected plaques may merge.");return out;}
function previousCheck(){const a=baseCheck();const t=edt1(Float64Array.from([Infinity,0,Infinity,Infinity]),4);const o=run({image:{width:5,height:1,pixelSizeUm:[2,1]},pixels:[Uint8Array.from([0,10,10,10,0]),Uint8Array.from([10,0,0,0,0])],regions:[],params:{a:0,b:1,ta:5,tb:5,bg:0,radius:2}});const b=o.tables[1].rows;return a.concat([{name:"anisotropic squared distance",got:t[3],expected:16,tolerance:0},{name:"near band pixels",got:b[1][2],expected:1,tolerance:0},{name:"middle band IBA1",got:b[2][3],expected:1,tolerance:0},{name:"far band pixels",got:b[3][2],expected:2,tolerance:0},{name:"plaque calibrated area",got:o.tables[2].rows[0][3],expected:2,tolerance:0}]);}

function check(){const out=run({image:{width:3,height:2,pixelSizeUm:[.5,2]},pixels:[Float64Array.from([10,10,0,0,10,0]),Float64Array.from([20,0,20,0,20,0])],regions:[{name:"roi",pixels:[0,0,1,2,3,4]}],params:{a:0,b:1,ta:5,tb:5,bg:2,radius:2}}),r=out.tables[0].rows[0],count=i=>out.images[i].data.reduce((s,v)=>s+(v===255),0)/3;return previousCheck().concat([{name:"ROI duplicate ignored",got:r[1],expected:5,tolerance:0},{name:"IBA1 mask",got:count(1),expected:3,tolerance:0},{name:"target mask",got:count(2),expected:3,tolerance:0},{name:"intersection mask",got:count(3),expected:2,tolerance:0},{name:"calibrated overlap area",got:r[13],expected:2,tolerance:0}]);}
