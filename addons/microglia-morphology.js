/* ZN-ADDON
{
  "id": "biomed-microglia-morphology",
  "name": "小胶质细胞骨架形态 / Microglia skeleton morphology",
  "version": "0.2.0",
  "api": 1,
  "purpose": "ROI foreground area and 2D skeleton graph metrics; use isolated single-cell ROIs.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Zhang and Suen. Commun ACM 1984. doi:10.1145/357994.358023",
    "Arganda-Carreras et al. Microsc Res Tech 2010. doi:10.1002/jemt.20829"
  ],
  "method": [
    "Fixed threshold; Zhang-Suen two-pass thinning; count skeleton pixels and graph degrees. Junction pixels are not independent branch points.",
    "Sholl graph intersections around foreground-centroid proxy (not validated soma); no exact soma boundary segmentation."
  ],
  "tested": "Synthetic line fixture only",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 0
  },
  "inputs": [
    {
      "key": "ch",
      "label": "IBA1通道 / IBA1 channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "th",
      "label": "原始阈值 / Raw threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "step",
      "label": "Sholl步长(px) / Radial step",
      "type": "number",
      "default": 5,
      "min": 0.1,
      "step": 0.5
    }
  ]
}
*/
function baseRun(input){const p=input.params,w=input.image.width,h=input.image.height,n=w*h,P=input.pixels[p.ch];if(!P||P.length!==n||!Number.isFinite(p.th))throw Error("Invalid input");const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[],rgb=new Uint8Array(n*3);const dx=[0,1,1,1,0,-1,-1,-1],dy=[-1,-1,0,1,1,1,0,-1];const um=input.image.pixelSizeUm,cal=um&&um.length===2&&um.every(v=>Number.isFinite(v)&&v>0);for(const r of regs){const m=new Uint8Array(n);let area=0;for(const i of new Set(r.pixels))if(Number.isInteger(i)&&i>=0&&i<n&&P[i]>p.th){m[i]=1;area++;rgb[i*3+1]=90;}const nb=i=>{const x=i%w,y=Math.floor(i/w);return dx.map((a,k)=>{const xx=x+a,yy=y+dy[k];return xx>=0&&xx<w&&yy>=0&&yy<h?m[yy*w+xx]:0;});};let changed=true;while(changed){changed=false;for(let pass=0;pass<2;pass++){const del=[];for(let i=0;i<n;i++)if(m[i]){const a=nb(i),b=a.reduce((s,v)=>s+v,0),t=a.reduce((s,v,k)=>s+(!v&&a[(k+1)%8]?1:0),0);if(b>=2&&b<=6&&t===1&&(pass===0?! (a[0]*a[2]*a[4]||a[2]*a[4]*a[6]):!(a[0]*a[2]*a[6]||a[0]*a[4]*a[6])))del.push(i);}for(const i of del)m[i]=0;if(del.length)changed=true;}}let sk=0,end=0,junc=0,len=0;for(let i=0;i<n;i++)if(m[i]){sk++;const a=nb(i),d=a.reduce((s,v)=>s+v,0);if(d===1)end++;if(d>=3)junc++;for(let k=2;k<=5;k++)if(a[k]){if(k%2&& (a[(k+7)%8]||a[(k+1)%8]))continue;len+=Math.hypot(dx[k]*(cal?um[0]:1),dy[k]*(cal?um[1]:1));}rgb[i*3]=255;rgb[i*3+1]=220;}rows.push([r.name,area,cal?area*um[0]*um[1]:NaN,sk,end,junc,len,cal?"um":"px"]);}return {notes:["单细胞ROI优先；整视野骨架不是逐细胞形态 / Isolated cell ROIs recommended.","连接点像素数不是分支数；长度为二维骨架图近似 / Junction pixels are not branch counts; approximate 2D graph length.","未分离胞体或进行Sholl分析 / Soma and Sholl not implemented."],tables:[{name:"骨架 / Skeleton",columns:["ROI","foreground_px2","foreground_um2","skeleton_pixels","endpoint_pixels","junction_pixels","graph_length","length_unit"],rows}],images:[{name:"Skeleton overlay / 骨架",width:w,height:h,data:rgb}]};}
function baseCheck(){const P=new Uint8Array(25);P[11]=P[12]=P[13]=10;const r=run({image:{width:5,height:5,pixelSizeUm:[.5,.5]},pixels:[P],regions:[],params:{ch:0,th:5}}).tables[0].rows[0];return [{name:"area",got:r[1],expected:3,tolerance:0},{name:"endpoints",got:r[4],expected:2,tolerance:0},{name:"length um",got:r[6],expected:1,tolerance:0}];}
function run(input){const out=baseRun(input),p=input.params,w=input.image.width,h=input.image.height,n=w*h,P=input.pixels[p.ch],pix=out.images[0].data,um=input.image.pixelSizeUm,cal=um&&um.length===2&&um.every(v=>Number.isFinite(v)&&v>0),step=p.step||5;
const rr=input.regions.filter(r=>!r.background),regs=rr.length?rr:[{name:"Whole image",pixels:Array.from({length:n},(_,i)=>i)}],rows=[];
for(const r of regs){const roi=new Uint8Array(n);let sx=0,sy=0,area=0;for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<n&&!roi[i]){roi[i]=1;if(P[i]>p.th){area++;sx+=i%w;sy+=Math.floor(i/w);}}
if(!area)continue;const cx=sx/area,cy=sy/area,skeleton=new Uint8Array(n),near=[];for(let i=0;i<n;i++)if(roi[i]&&pix[i*3]===255&&P[i]>p.th){skeleton[i]=1;near.push(i);}
const hits=new Map();for(const i of near){const x=i%w,y=Math.floor(i/w),r0=Math.hypot((x-cx)*(cal?um[0]:1),(y-cy)*(cal?um[1]:1));for(const [dx,dy] of [[1,0],[0,1],[1,1],[-1,1]]){const xx=x+dx,yy=y+dy;if(xx<0||xx>=w||yy<0||yy>=h||!skeleton[yy*w+xx])continue;const r1=Math.hypot((xx-cx)*(cal?um[0]:1),(yy-cy)*(cal?um[1]:1));const lower=Math.min(r0,r1),upper=Math.max(r0,r1);for(let j=Math.floor(lower/step)+1;j*step<=upper;j++)hits.set(j,(hits.get(j)||0)+1);}}
for(const [j,count] of Array.from(hits).sort((a,b)=>a[0]-b[0]))rows.push([r.name,cx,cy,j*step,count,cal?"um":"px"]);}
out.tables.push({name:"Sholl骨架径向交点 / Radial crossings",columns:["ROI","centroid_x_px","centroid_y_px","radius","edge_crossings","radius_unit"],rows});out.notes.push("Sholl center is foreground centroid (not confirmed soma); crossings count graph edges and can overcount diagonal links. Validate against Fiji.");
return out;}
function check(){const a=baseCheck();const P=new Uint8Array(25);P[11]=P[12]=P[13]=10;const z=run({image:{width:5,height:5,pixelSizeUm:[.5,.5]},pixels:[P],regions:[],params:{ch:0,th:5,step:.5}}).tables[1].rows[0];return a.concat([{name:"Sholl center x",got:z[1],expected:2,tolerance:0},{name:"Sholl line crossings",got:z[4],expected:2,tolerance:0}]);}