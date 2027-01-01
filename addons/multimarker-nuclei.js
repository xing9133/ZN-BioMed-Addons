/* ZN-ADDON
{
  "id": "biomed-multimarker-nuclei",
  "name": "多标记核阳性分类 / Multi-marker nuclear classification",
  "version": "0.3.0",
  "api": 1,
  "purpose": "Nuclear marker positivity for EdU, Ki67, TUNEL and dual nuclear markers.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Carpenter et al. Genome Biol 2006;7:R100. doi:10.1186/gb-2006-7-10-r100"
  ],
  "method": [
    "8-connected thresholded nuclear masks; classify by mean raw nuclear marker intensity using fixed thresholds.",
    "Optional cropped distance flooding with one marker per regional maximum plateau.",
    "Optional within-nucleus positive pixel fraction using the same raw marker threshold as mean rule; independent accepted and positive masks."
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
    },
    {
      "key": "split",
      "label": "尝试拆分粘连核 / Split touching nuclei",
      "type": "check",
      "default": false
    },
    {
      "key": "sep",
      "label": "最小种子间距(px) / Seed spacing",
      "type": "number",
      "default": 4,
      "min": 2
    },
    {
      "key": "mode",
      "label": "阳性判定 / Positivity rule",
      "type": "choice",
      "options": [
        "Mean / 均值",
        "Fraction / 阳性面积比例",
        "Both / 同时满足"
      ],
      "default": "Mean / 均值"
    },
    {
      "key": "af",
      "label": "A最小阳性面积比例(%) / A minimum positive fraction",
      "type": "number",
      "default": 20,
      "min": 0,
      "max": 100
    },
    {
      "key": "bf",
      "label": "B最小阳性面积比例(%) / B minimum positive fraction",
      "type": "number",
      "default": 20,
      "min": 0,
      "max": 100
    },
    {
      "key": "max",
      "label": "最大核面积(0不限) / Maximum nuclear area",
      "type": "number",
      "default": 0,
      "min": 0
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

function run(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,N=input.pixels[p.n],A=input.pixels[p.a],B=p.dual?input.pixels[p.b]:null;if(!N||!A||N.length!==n||A.length!==n||p.n===p.a||p.dual&&(!B||B.length!==n||p.b===p.a||p.b===p.n))throw Error("Distinct valid channels required");if(![p.nt,p.at,p.min,...(p.dual?[p.bt]:[])].every(Number.isFinite)||p.min<1)throw Error("Invalid thresholds");const mode=p.mode||"Mean / 均值",af=p.af??20,bf=p.bf??20,max=p.max??0;if(!["Mean / 均值","Fraction / 阳性面积比例","Both / 同时满足"].includes(mode)||![af,bf,max].every(Number.isFinite)||af<0||af>100||bf<0||bf>100||max<0||max>0&&max<p.min)throw Error("Invalid positivity or area parameters");const classify=(mean,threshold,fraction,cutoff)=>mode.startsWith("Mean")?mean>threshold:mode.startsWith("Fraction")?fraction>0&&fraction>=cutoff:mean>threshold&&fraction>0&&fraction>=cutoff;const acceptedMask=new Uint8Array(n*3),aMask=new Uint8Array(n*3),bMask=new Uint8Array(n*3),rejectedMask=new Uint8Array(n*3);const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],objects=[],rgb=new Uint8Array(n*3);for(const r of regs){const roi=new Uint8Array(n),m=new Uint8Array(n);for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n){roi[i]=1;if(!Number.isFinite(N[i])||!Number.isFinite(A[i])||B&&!Number.isFinite(B[i]))throw Error("Nonfinite pixel");if(N[i]>p.nt)m[i]=1;}let total=0,pa=0,pb=0,both=0,rejected=0;for(let i=0;i<n;i++)if(m[i]){const q=[i];m[i]=0;let sa=0,sb=0,edge=false;for(let j=0;j<q.length;j++){const k=q[j],x=k%w,y=Math.floor(k/w);sa+=A[k];if(B)sb+=B[k];for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx<0||xx>=w||yy<0||yy>=h||!roi[z]){edge=true;continue;}if(m[z]){m[z]=0;q.push(z);}}}for(const piece of (p.split?wsSplit(q,w,h,p.sep):[q])){if(piece.length<p.min||max>0&&piece.length>max||p.edge&&edge){rejected++;for(const k of piece)rejectedMask.fill(255,k*3,k*3+3);continue;}const a=piece.reduce((s,i)=>s+A[i],0)/piece.length,b=B?piece.reduce((s,i)=>s+B[i],0)/piece.length:NaN,fa=100*piece.filter(i=>A[i]>p.at).length/piece.length,fb=B?100*piece.filter(i=>B[i]>p.bt).length/piece.length:NaN,ap=classify(a,p.at,fa,af),bp=B&&classify(b,p.bt,fb,bf);total++;pa+=+ap;pb+=+!!bp;both+=Number(!!(ap&&bp));objects.push([r.name,total,piece.length,a,b,+ap,B?+!!bp:NaN,fa,fb]);for(const k of piece){acceptedMask.fill(255,k*3,k*3+3);if(ap)aMask.fill(255,k*3,k*3+3);if(bp)bMask.fill(255,k*3,k*3+3);rgb[3*k]=ap?255:0;rgb[3*k+1]=bp?255:0;rgb[3*k+2]=ap||bp?0:200;}}}rows.push([r.name,total,pa,total?100*pa/total:NaN,B?pb:NaN,B&&total?100*pb/total:NaN,B?both:NaN,B&&total?100*both/total:NaN,rejected]);}return {used:[{name:"positivity rule",value:mode},{name:"A pixel fraction cutoff (%)",value:af},{name:"B pixel fraction cutoff (%)",value:bf},{name:"maximum nuclear area",value:max}],notes:["Masks are unions across ROIs; rejected and accepted masks can overlap for overlapping ROIs. Fraction thresholds require assay-specific controls.","Nuclear markers only; optional candidate split; touching nuclei may still merge. Thresholds require controls; TUNEL positivity is not definitive apoptosis.","仅适用于核内标记；粘连核可能合并；TUNEL阳性不等同确证凋亡。"],tables:[{name:"Summary / 汇总",columns:["ROI","nuclei","A_positive","A_percent","B_positive","B_percent","double_positive","double_percent","rejected"],rows},{name:"Nuclei / 细胞核",columns:["ROI","id","area_px2","A_raw_MFI","B_raw_MFI","A_positive","B_positive","A_positive_pixel_percent","B_positive_pixel_percent"],rows:objects}],images:[{name:"Classes / 分类",width:w,height:h,data:rgb},{name:"有效核 / Accepted nuclei",width:w,height:h,data:acceptedMask},{name:"A阳性核 / A positive nuclei",width:w,height:h,data:aMask},...(B?[{name:"B阳性核 / B positive nuclei",width:w,height:h,data:bMask}]:[]),{name:"排除核 / Rejected nuclei",width:w,height:h,data:rejectedMask}]};}
function oldCheck(){const input={image:{width:5,height:1},pixels:[[10,0,10,0,10],[20,0,0,0,20],[0,0,20,0,20]].map(x=>Uint8Array.from(x)),regions:[],params:{n:0,a:1,b:2,dual:true,nt:5,at:5,bt:5,min:1,edge:false}},r=run(input).tables[0].rows[0];return [{name:"nuclei",got:r[1],expected:3,tolerance:0},{name:"A",got:r[2],expected:2,tolerance:0},{name:"B",got:r[4],expected:2,tolerance:0},{name:"double",got:r[6],expected:1,tolerance:0},{name:"double percent",got:r[7],expected:100/3,tolerance:1e-9},{name:"edge exclusion",got:run({...input,params:{...input.params,edge:true}}).tables[0].rows[0][1],expected:0,tolerance:0}];}
function previousCheck(){const w=17,h=11,N=new Uint8Array(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)if((x-5)**2+(y-5)**2<=16||(x-11)**2+(y-5)**2<=16)N[y*w+x]=10;const f={image:{width:w,height:h},pixels:[N,N.slice()],regions:[],params:{n:0,a:1,dual:false,nt:5,at:5,min:1,edge:false,sep:4,split:true}};return oldCheck().concat(splitChecks(),[{name:'single marker split',got:run(f).tables[0].rows[0][1],expected:2,tolerance:0}])}

function check(){const f={image:{width:5,height:1},pixels:[Uint8Array.from([10,10,0,10,10]),Uint8Array.from([12,0,0,8,8])],regions:[],params:{n:0,a:1,dual:false,nt:5,at:7,min:1,edge:false,af:50}};const test=(name,got,expected)=>({name,got,expected,tolerance:0});const mean=run(f),frac=run({...f,params:{...f.params,mode:"Fraction / 阳性面积比例"}}),both=run({...f,params:{...f.params,mode:"Both / 同时满足"}}),reject=run({...f,params:{...f.params,max:1}});return previousCheck().concat([test("mean positives",mean.tables[0].rows[0][2],1),test("fraction positives",frac.tables[0].rows[0][2],2),test("both positives",both.tables[0].rows[0][2],1),test("fraction 50 percent",frac.tables[1].rows[0][7],50),test("accepted mask",frac.images[1].data.filter(x=>x===255).length,12),test("positive mask",frac.images[2].data.filter(x=>x===255).length,12),test("max area exclusion",reject.tables[0].rows[0][1],0),test("rejected mask",reject.images[3].data.filter(x=>x===255).length,12)])}
