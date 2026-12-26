/* ZN-ADDON
{
  "id": "biomed-c11-bodipy-oxidation",
  "name": "C11-BODIPY脂质过氧化 / C11-BODIPY oxidation",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Background-corrected dual-channel ROI fluorescence ratios, not absolute biochemical concentration.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "https://doi.org/10.1016/S0891-5849(02)00848-5"
  ],
  "method": [
    "Sum raw intensities over identical ROI; subtract background times pixel count; ratios of corrected means, no clipping."
  ],
  "tested": "Synthetic known-answer fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 2,
    "regions": 0
  },
  "inputs": [
    {
      "key": "r",
      "label": "还原型红色 / Reduced red",
      "type": "channel",
      "default": 0
    },
    {
      "key": "g",
      "label": "氧化型绿色 / Oxidized green",
      "type": "channel",
      "default": 1
    },
    {
      "key": "br",
      "label": "红色背景 / Red background",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "bg",
      "label": "绿色背景 / Green background",
      "type": "number",
      "default": 0,
      "min": 0
    }
  ]
}
*/
function run(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,R=input.pixels[p.r],G=input.pixels[p.g];if(p.r===p.g||!R||!G||R.length!==n||G.length!==n||![p.br,p.bg].every(x=>Number.isFinite(x)&&x>=0))throw Error("Invalid channels or background");const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[];for(const r of regs){let a=0,b=0,k=0;for(const i of new Set(r.pixels)){if(!Number.isInteger(i)||i<0||i>=n)continue;if(!Number.isFinite(R[i])||!Number.isFinite(G[i]))throw Error("Nonfinite pixel");a+=R[i];b+=G[i];k++;}const x=k?a/k-p.br:NaN,y=k?b/k-p.bg:NaN;rows.push([r.name,k,k?a/k:NaN,k?b/k:NaN,x,y,x>=0&&y>0?x/y:NaN,y>=0&&x>0?y/x:NaN,x>=0&&y>=0&&x+y>0?y/(x+y):NaN]);}return {notes:["Use matched acquisition settings and background controls. Ratios are relative fluorescence, not absolute membrane potential or oxidation fraction.","采用相同采集条件及背景对照；负校正值不截断，非法比值留空。"],used:[{name:"Red background",value:p.br},{name:"Green background",value:p.bg}],tables:[{name:"双通道比值 / Dual-channel ratio",columns:["ROI","pixels","red_raw_MFI","green_raw_MFI","red_corrected_MFI","green_corrected_MFI","red_green_ratio","green_red_ratio","green_signal_fraction"],rows}]};}
function check(){const input={image:{width:2,height:1},pixels:[Uint16Array.from([12,22]),Uint16Array.from([7,7])],regions:[],params:{r:0,g:1,br:2,bg:2}},a=run(input).tables[0].rows[0],b=run({...input,params:{...input.params,bg:7}}).tables[0].rows[0];return [{name:"red corrected",got:a[4],expected:15,tolerance:0},{name:"green corrected",got:a[5],expected:5,tolerance:0},{name:"red green ratio",got:a[6],expected:3,tolerance:0},{name:"green fraction",got:a[8],expected:.25,tolerance:0},{name:"zero denominator rejected",got:Number.isNaN(b[6])?1:0,expected:1,tolerance:0}];}