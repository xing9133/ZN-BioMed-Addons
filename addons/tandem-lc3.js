/* ZN-ADDON
{
  "id": "biomed-tandem-lc3",
  "name": "LC3双荧光斑点 / Tandem LC3 puncta",
  "version": "0.2.0",
  "api": 1,
  "purpose": "Red connected puncta classified by green overlap; candidate counts only.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Klionsky et al. Autophagy 2021. doi:10.1080/15548627.2020.1797280"
  ],
  "method": [
    "Threshold separate raw channels; 8-connected red components; classify by fraction overlapping green mask.",
    "Optional marker-controlled descending Euclidean distance watershed for connected candidates; peak spacing controls potential oversegmentation."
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

function run(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,R=input.pixels[p.r],G=input.pixels[p.g];if(p.r===p.g||!R||!G||R.length!==n||G.length!==n)throw Error("Two distinct channels required");if(!(p.overlap>0&&p.overlap<=1&&p.min>=1&&p.max>=p.min))throw Error("Invalid parameters");const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],objects=[],rgb=new Uint8Array(n*3);for(const r of regs){const m=new Uint8Array(n);for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n&&R[i]>p.rt)m[i]=1;let dual=0,red=0,amb=0,rejected=0;for(let i=0;i<n;i++){if(!m[i])continue;const q=[i];m[i]=0;let g=0;for(let k=0;k<q.length;k++){const j=q[k],x=j%w,y=Math.floor(j/w);if(G[j]>p.gt)g++;for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx>=0&&xx<w&&yy>=0&&yy<h&&m[z]){m[z]=0;q.push(z);}}}for(const piece of (p.split?wsSplit(q,w,h,p.sep):[q])){if(piece.length<p.min||piece.length>p.max){rejected++;continue;}const gg=piece.reduce((s,j)=>s+(G[j]>p.gt?1:0),0);const f=gg/piece.length,kind=f>=p.overlap?"dual":gg===0?"red-only":"ambiguous";if(kind==="dual")dual++;else if(kind==="red-only")red++;else amb++;objects.push([r.name,piece.length,f,kind]);for(const j of piece){rgb[j*3]=255;rgb[j*3+1]=kind==="dual"?255:kind==="ambiguous"?100:0;}}}rows.push([r.name,dual,red,amb,rejected,dual+red?red/(dual+red):NaN]);}return {notes:["静态斑点不是自噬通量证明 / Static puncta do not establish flux.","分水岭仅为可选候选分离；阈值、种子间距和通道配准需验证 / No touching-puncta separation; calibrate thresholds and overlap."],tables:[{name:"LC3 summary / 汇总",columns:["ROI","dual_candidates","red_only_candidates","ambiguous","rejected","red_only_fraction_classified"],rows},{name:"Objects / 对象",columns:["ROI","area_px2","green_overlap_fraction","class"],rows:objects}],images:[{name:"Candidate classes / 分类",width:w,height:h,data:rgb}]};}
function check(){const r=run({image:{width:5,height:1},pixels:[Uint8Array.from([10,0,10,0,10]),Uint8Array.from([10,0,0,0,10])],regions:[],params:{r:0,g:1,rt:5,gt:5,min:1,max:5,overlap:.5}}).tables[0].rows[0];const w=17,h=11,R=new Uint8Array(w*h),G=new Uint8Array(w*h);for(let y=0;y<h;y++)for(let x=0;x<w;x++)if((x-5)**2+(y-5)**2<=16||(x-11)**2+(y-5)**2<=16)R[y*w+x]=10;const obj={image:{width:w,height:h},pixels:[R,G],regions:[],params:{r:0,g:1,rt:5,gt:5,min:1,max:1000,overlap:.5,sep:4}};const a=run({...obj,params:{...obj.params,split:true}}).tables[0].rows[0],b=run({...obj,params:{...obj.params,split:false}}).tables[0].rows[0];return [{name:"touching red puncta split",got:a[2],expected:2,tolerance:0},{name:"touching red puncta unsplit",got:b[2],expected:1,tolerance:0},{name:"dual",got:r[1],expected:2,tolerance:0},{name:"red only",got:r[2],expected:1,tolerance:0},{name:"fraction",got:r[5],expected:1/3,tolerance:1e-9}];}