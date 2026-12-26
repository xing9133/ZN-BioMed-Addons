/* ZN-ADDON
{
  "id": "biomed-iba1-cd68",
  "name": "IBA1/CD68空间重叠定量 / IBA1 CD68 overlap",
  "version": "0.2.0",
  "api": 1,
  "purpose": "Two-dimensional thresholded overlap and raw intensity; not proof of uptake.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Manders et al. J Microsc 1993. doi:10.1111/j.1365-2818.1993.tb03313.x"
  ],
  "method": [
    "Fixed raw thresholds; binary intersection and directional area fractions; raw target intensity inside IBA1 mask.",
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
      "label": "CD68通道 / Target channel",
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
    }
  ]
}
*/
function run(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,A=input.pixels[p.a],B=input.pixels[p.b];if(p.a===p.b||!A||!B||A.length!==n||B.length!==n)throw Error("Two distinct channels required");if(![p.ta,p.tb,p.bg].every(x=>Number.isFinite(x)&&x>=0))throw Error("Invalid thresholds");const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],rgb=new Uint8Array(n*3),ma=new Uint8Array(n*3),mb=new Uint8Array(n*3),mc=new Uint8Array(n*3);const um=input.image.pixelSizeUm,scale=um&&um.length===2&&um.every(v=>Number.isFinite(v)&&v>0)?um[0]*um[1]:NaN;for(const r of regs){let a=0,b=0,c=0,s=0,cs=0,total=0;for(const i of new Set(r.pixels)){if(!Number.isInteger(i)||i<0||i>=n)continue;if(!Number.isFinite(A[i])||!Number.isFinite(B[i]))throw Error("Nonfinite pixel");total++;const x=A[i]>p.ta,y=B[i]>p.tb;if(x){a++;s+=B[i]-p.bg;}if(y)b++;if(x&&y){c++;cs+=B[i]-p.bg;}if(x)ma.fill(255,i*3,i*3+3);if(y)mb.fill(255,i*3,i*3+3);if(x&&y)mc.fill(255,i*3,i*3+3);rgb[i*3]=y?255:0;rgb[i*3+1]=x?255:0;}if(total)rows.push([r.name,total,a,b,c,100*b/total,a?100*c/a:NaN,b?100*c/b:NaN,a?s/a:NaN,s,cs,a*scale,b*scale,c*scale]);}return {notes:["二维重叠不证明吞噬或胞内定位 / 2D overlap is not evidence of uptake.","固定阈值须经对照校准 / Calibrate thresholds before comparison."],tables:[{name:"空间重叠 / Overlap",columns:["ROI","pixels","IBA1_pixels","target_pixels","overlap_pixels","target_area_percent","overlap_per_IBA1_percent","overlap_per_target_percent","target_MFI_in_IBA1_corrected","target_integral_in_IBA1_corrected","overlap_integral_corrected","IBA1_area_um2","target_area_um2","overlap_area_um2"],rows}],images:[{name:"IBA1 green / target red",width:w,height:h,data:rgb},{name:"IBA1 binary mask",width:w,height:h,data:ma},{name:"Target binary mask",width:w,height:h,data:mb},{name:"Intersection binary mask",width:w,height:h,data:mc}]};}
function previousCheck(){const r=run({image:{width:2,height:2},pixels:[Uint8Array.from([10,10,0,0]),Uint8Array.from([20,0,20,0])],regions:[],params:{a:0,b:1,ta:5,tb:5,bg:2}}).tables[0].rows[0];return [{name:"intersection",got:r[4],expected:1,tolerance:0},{name:"directional overlap",got:r[6],expected:50,tolerance:0},{name:"corrected MFI",got:r[8],expected:8,tolerance:0}];}
function check(){const out=run({image:{width:3,height:2,pixelSizeUm:[.5,2]},pixels:[Float64Array.from([10,10,0,0,10,0]),Float64Array.from([20,0,20,0,20,0])],regions:[{name:"roi",pixels:[0,0,1,2,3,4]}],params:{a:0,b:1,ta:5,tb:5,bg:2,radius:2}}),r=out.tables[0].rows[0],count=i=>out.images[i].data.reduce((s,v)=>s+(v===255),0)/3;return previousCheck().concat([{name:"ROI duplicate ignored",got:r[1],expected:5,tolerance:0},{name:"IBA1 mask",got:count(1),expected:3,tolerance:0},{name:"target mask",got:count(2),expected:3,tolerance:0},{name:"intersection mask",got:count(3),expected:2,tolerance:0},{name:"calibrated overlap area",got:r[13],expected:2,tolerance:0}]);}
