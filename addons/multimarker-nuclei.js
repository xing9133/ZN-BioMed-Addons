/* ZN-ADDON
{
  "id": "biomed-multimarker-nuclei",
  "name": "多标记核阳性分类 / Multi-marker nuclear classification",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Nuclear marker positivity for EdU, Ki67, TUNEL and dual nuclear markers.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Carpenter et al. Genome Biol 2006;7:R100. doi:10.1186/gb-2006-7-10-r100"
  ],
  "method": [
    "8-connected thresholded nuclear masks; classify by mean raw nuclear marker intensity using fixed thresholds."
  ],
  "tested": "Synthetic fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 2,
    "regions": 0
  },
  "inputs": [
    {
      "key": "n",
      "label": "DAPI / Nucleus",
      "type": "channel",
      "default": 0
    },
    {
      "key": "a",
      "label": "标记A / Marker A",
      "type": "channel",
      "default": 1
    },
    {
      "key": "dual",
      "label": "双标记 / Dual marker",
      "type": "check",
      "default": false
    },
    {
      "key": "b",
      "label": "标记B / Marker B",
      "type": "channel",
      "default": 2
    },
    {
      "key": "nt",
      "label": "核阈值 / Nuclear threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "at",
      "label": "A核均值阈值 / A mean threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "bt",
      "label": "B核均值阈值 / B mean threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小核面积(px²) / Minimum nuclear area",
      "type": "number",
      "default": 10,
      "min": 1
    },
    {
      "key": "edge",
      "label": "排除边缘核 / Exclude edge nuclei",
      "type": "check",
      "default": true
    }
  ]
}
*/
function run(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,N=input.pixels[p.n],A=input.pixels[p.a],B=p.dual?input.pixels[p.b]:null;if(!N||!A||N.length!==n||A.length!==n||p.n===p.a||p.dual&&(!B||B.length!==n||p.b===p.a||p.b===p.n))throw Error("Distinct valid channels required");if(![p.nt,p.at,p.bt,p.min].every(Number.isFinite)||p.min<1)throw Error("Invalid thresholds");const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],objects=[],rgb=new Uint8Array(n*3);for(const r of regs){const roi=new Uint8Array(n),m=new Uint8Array(n);for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n){roi[i]=1;if(!Number.isFinite(N[i])||!Number.isFinite(A[i])||B&&!Number.isFinite(B[i]))throw Error("Nonfinite pixel");if(N[i]>p.nt)m[i]=1;}let total=0,pa=0,pb=0,both=0,rejected=0;for(let i=0;i<n;i++)if(m[i]){const q=[i];m[i]=0;let sa=0,sb=0,edge=false;for(let j=0;j<q.length;j++){const k=q[j],x=k%w,y=Math.floor(k/w);sa+=A[k];if(B)sb+=B[k];for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx<0||xx>=w||yy<0||yy>=h||!roi[z]){edge=true;continue;}if(m[z]){m[z]=0;q.push(z);}}}if(q.length<p.min||p.edge&&edge){rejected++;continue;}const a=sa/q.length,b=B?sb/q.length:NaN,ap=a>p.at,bp=B&&b>p.bt;total++;pa+=+ap;pb+=+!!bp;both+=+(ap&&bp);objects.push([r.name,total,q.length,a,b,+ap,B?+!!bp:NaN]);for(const k of q){rgb[3*k]=ap?255:0;rgb[3*k+1]=bp?255:0;rgb[3*k+2]=ap||bp?0:200;}}rows.push([r.name,total,pa,total?100*pa/total:NaN,B?pb:NaN,B&&total?100*pb/total:NaN,B?both:NaN,B&&total?100*both/total:NaN,rejected]);}return {notes:["Nuclear markers only; touching nuclei may merge. Thresholds require controls; TUNEL positivity is not definitive apoptosis.","仅适用于核内标记；粘连核可能合并；TUNEL阳性不等同确证凋亡。"],tables:[{name:"Summary / 汇总",columns:["ROI","nuclei","A_positive","A_percent","B_positive","B_percent","double_positive","double_percent","rejected"],rows},{name:"Nuclei / 细胞核",columns:["ROI","id","area_px2","A_raw_MFI","B_raw_MFI","A_positive","B_positive"],rows:objects}],images:[{name:"Classes / 分类",width:w,height:h,data:rgb}]};}
function check(){const input={image:{width:5,height:1},pixels:[[10,0,10,0,10],[20,0,0,0,20],[0,0,20,0,20]].map(x=>Uint8Array.from(x)),regions:[],params:{n:0,a:1,b:2,dual:true,nt:5,at:5,bt:5,min:1,edge:false}},r=run(input).tables[0].rows[0];return [{name:"nuclei",got:r[1],expected:3,tolerance:0},{name:"A",got:r[2],expected:2,tolerance:0},{name:"B",got:r[4],expected:2,tolerance:0},{name:"double",got:r[6],expected:1,tolerance:0},{name:"double percent",got:r[7],expected:100/3,tolerance:1e-9},{name:"edge exclusion",got:run({...input,params:{...input.params,edge:true}}).tables[0].rows[0][1],expected:0,tolerance:0}];}