/* ZN-ADDON
{
  "id": "biomed-microglia-morphology",
  "name": "小胶质细胞骨架形态 / Microglia skeleton morphology",
  "version": "0.3.1",
  "api": 1,
  "purpose": "ROI foreground area and 2D skeleton graph metrics; use isolated single-cell ROIs.",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Zhang and Suen. Commun ACM 1984. doi:10.1145/357994.358023",
    "Arganda-Carreras et al. Microsc Res Tech 2010. doi:10.1002/jemt.20829",
    "Microglial morphology, Front Cell Neurosci 2022 doi:10.3389/fncel.2021.811061"
  ],
  "method": [
    "Per-ROI padded thinning and undirected graph with diagonal shortcut suppression; soma optional verified mask; Sholl radial crossings from same ROI graph, not combined overlay.",
    "Export foreground and skeleton binary masks; flag disconnected foreground and ROI boundary contact."
  ],
  "tested": "Synthetic fixtures only",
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
      "label": "Sholl步长(有标定µm，否则px) / Radial step",
      "type": "number",
      "default": 5,
      "min": 0.1,
      "step": 0.5
    },
    {
      "key": "center",
      "label": "中心定义 / Soma center",
      "type": "choice",
      "options": [
        "Foreground centroid proxy / 前景质心",
        "Verified soma ROI / 已核对胞体ROI"
      ],
      "default": "Foreground centroid proxy / 前景质心"
    }
  ]
}
*/

function setup(input,channels){
 const {width:w,height:h,pixelSizeUm:s}=input.image,n=w*h;
 if(!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1)throw Error("Invalid image dimensions");
 if(new Set(channels).size!==channels.length||channels.some(c=>!input.pixels[c]||input.pixels[c].length!==n))throw Error("Distinct valid channels required");
 const arrays=channels.map(c=>input.pixels[c]),regions=(input.regions||[]).filter(r=>!r.background);
 const scale=Array.isArray(s)&&s.length===2&&s.every(v=>Number.isFinite(v)&&v>0)?s:null;
 return {w,h,n,arrays,scale,regions:regions.length?regions:[{name:"Whole image",pixels:null}],rgb:new Uint8Array(3*n)};
}
function maskFor(r,c){
 const m=new Uint8Array(c.n);
 if(r.pixels===null)m.fill(1);else for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<c.n)m[i]=1;
 for(let i=0;i<c.n;i++)if(m[i]&&c.arrays.some(a=>!Number.isFinite(a[i])))throw Error("Nonfinite ROI pixel");
 return m;
}
function threshold(a,roi,t){return Uint8Array.from(roi,(v,i)=>v&&a[i]>t?1:0)}
function components(m,w,h){
 const left=m.slice(),out=[];
 for(let i=0;i<left.length;i++)if(left[i]){
  const q=[i];left[i]=0;
  for(let j=0;j<q.length;j++){const k=q[j],x=k%w,y=Math.floor(k/w);
   for(let dy=-1;dy<=1;dy++)for(let dx=-1;dx<=1;dx++){const xx=x+dx,yy=y+dy,z=yy*w+xx;if(xx>=0&&xx<w&&yy>=0&&yy<h&&left[z]){left[z]=0;q.push(z)}}
  }out.push(q);
 }return out;
}
function edge(q,roi,w,h){return q.some(k=>{const x=k%w,y=Math.floor(k/w);return x===0||y===0||x===w-1||y===h-1||!roi[k-1]||!roi[k+1]||!roi[k-w]||!roi[k+w]})}
function color(c,q,r,g,b){for(const i of q){c.rgb[3*i]=r;c.rgb[3*i+1]=g;c.rgb[3*i+2]=b}}
function table(name,columns,rows){return {name,columns,rows}}
function result(c,tables,notes,params){return {tables,notes,used:Object.entries(params).filter(([,value])=>typeof value==='number').map(([name,value])=>({name,value})),images:[{name:"QC mask / 质控掩膜",width:c.w,height:c.h,data:c.rgb}]}}
function avg(sum,n){return n?sum/n:NaN}
function valid(p,keys){if(keys.some(k=>!Number.isFinite(p[k])||p[k]<0))throw Error("Invalid numeric parameters")}
function test(name,got,expected,tolerance=1e-9){return {name,got,expected,tolerance}}
function fixture(w,h,pixels,params,regions=[]){return {image:{width:w,height:h,pixelSizeUm:[0.5,0.5]},pixels:pixels.map(a=>Uint16Array.from(a)),params,regions}}

function thin(m,w,h){
 const W=w+2,H=h+2,a=new Uint8Array(W*H);for(let y=0;y<h;y++)a.set(m.subarray(y*w,(y+1)*w),(y+1)*W+1);
 let change=true;while(change){change=false;for(let phase=0;phase<2;phase++){const del=[];
  for(let y=1;y<H-1;y++)for(let x=1;x<W-1;x++){const i=y*W+x;if(!a[i])continue;
   const p=[a[i-W],a[i-W+1],a[i+1],a[i+W+1],a[i+W],a[i+W-1],a[i-1],a[i-W-1]],B=p.reduce((s,x)=>s+x,0);
   if(B<2||B>6)continue;let A=0;for(let j=0;j<8;j++)if(!p[j]&&p[(j+1)%8])A++;if(A!==1)continue;
   if(phase===0?(p[0]*p[2]*p[4]||p[2]*p[4]*p[6]):(p[0]*p[2]*p[6]||p[0]*p[4]*p[6]))continue;
   del.push(i);
  }for(const i of del)a[i]=0;if(del.length)change=true;
 }}
 const out=new Uint8Array(w*h);for(let y=0;y<h;y++)out.set(a.subarray((y+1)*W+1,(y+1)*W+1+w),y*w);return out;
}
function graph(m,w,h,s){
 const adj=new Map(),units=s||[1,1];let length=0,links=0;
 for(let i=0;i<m.length;i++)if(m[i])adj.set(i,[]);
 for(const [i,neighbors] of adj){const x=i%w,y=Math.floor(i/w);for(const [dx,dy] of [[1,0],[0,1],[1,1],[-1,1]]){const xx=x+dx,yy=y+dy,j=yy*w+xx;if(xx<0||xx>=w||yy<0||yy>=h||!m[j])continue;
  if(dx&&dy&&(m[y*w+xx]||m[yy*w+x]))continue;
  const d=Math.hypot(dx*units[0],dy*units[1]);neighbors.push(j);adj.get(j).push(i);links++;length+=d;
 }}
 let ends=0,junction=0,isolated=0,nets=0,linear=0,cycles=0,count=0;const jmask=new Uint8Array(m.length),seen=new Set();
 for(const [i,a] of adj){if(a.length===1)ends++;if(a.length===0)isolated++;if(a.length>=3){junction++;jmask[i]=1}}
 for(const [i] of adj)if(!seen.has(i)){count++;let branched=false,sum=0;const q=[i];seen.add(i);for(let j=0;j<q.length;j++){const a=adj.get(q[j]);sum+=a.length;if(a.length>=3)branched=true;for(const v of a)if(!seen.has(v)){seen.add(v);q.push(v)}}const rank=sum/2-q.length+1;cycles+=rank;if(branched||rank>0)nets++;else if(q.length>1)linear++}
 return {length,links,ends,junction,junctionClusters:components(jmask,w,h).length,isolated,nets,linear,cycles,count,vertices:adj.size,jmask,adj};
}
function run(input){const p=input.params,c=setup(input,[p.ch]),[A]=c.arrays,step=p.step===undefined?5:p.step;if(!Number.isFinite(p.th)||p.th<0||!Number.isFinite(step)||step<=0)throw Error("Invalid threshold/radial step");
 const useSoma=p.center==="Verified soma ROI / 已核对胞体ROI",rs=c.regions.filter(r=>!String(r.name).endsWith("/soma")),somata=c.regions.filter(r=>String(r.name).endsWith("/soma"));if(!rs.length)throw Error("Draw cell ROI");
 const rows=[],radial=[],fgMask=new Uint8Array(c.n*3),skMask=new Uint8Array(c.n*3),unit=c.scale?"um":"px",units=c.scale||[1,1];
 for(const r of rs){const roi=maskFor(r,c),m=threshold(A,roi,p.th);let area=0,sx=0,sy=0;for(let i=0;i<c.n;i++)if(m[i]){fgMask.fill(255,i*3,i*3+3);area++;sx+=i%c.w;sy+=Math.floor(i/c.w);color(c,[i],0,70,0)}
 const soma=new Uint8Array(c.n);let sn=0,ssx=0,ssy=0;if(useSoma){const sr=somata.filter(s=>s.name===r.name+"/soma");if(sr.length!==1)throw Error("One matching soma ROI named cell/soma required");const sm=maskFor(sr[0],c);for(let i=0;i<c.n;i++)if(sm[i]){if(!roi[i])throw Error("Soma must be inside cell ROI");soma[i]=1;sn++;ssx+=i%c.w;ssy+=Math.floor(i/c.w)}if(!sn)throw Error("Empty soma")}
 const cx=useSoma?ssx/sn:avg(sx,area),cy=useSoma?ssy/sn:avg(sy,area),sk=thin(m,c.w,c.h);for(const q of components(m,c.w,c.h))if(!q.some(i=>sk[i]))sk[q[Math.floor(q.length/2)]]=1;
 const fgComponents=components(m,c.w,c.h),clipped=fgComponents.some(q=>edge(q,roi,c.w,c.h));for(let i=0;i<c.n;i++)if(sk[i])skMask.fill(255,i*3,i*3+3);const g=graph(sk,c.w,c.h,c.scale),hits=new Map();let process=0,attachment=0,maxRadius=0;const radialOf=i=>Math.hypot((i%c.w-cx)*units[0],(Math.floor(i/c.w)-cy)*units[1]);
 for(const [i,ns] of g.adj){maxRadius=Math.max(maxRadius,radialOf(i));color(c,[i],g.jmask[i]?255:0,g.jmask[i]?0:220,0);for(const j of ns)if(i<j){const x=(i%c.w-cx)*units[0],y=(Math.floor(i/c.w)-cy)*units[1],dx=(j%c.w-i%c.w)*units[0],dy=(Math.floor(j/c.w)-Math.floor(i/c.w))*units[1],len=Math.hypot(dx,dy),r0=Math.hypot(x,y),r1=Math.hypot(x+dx,y+dy);if(useSoma){if(!soma[i]&&!soma[j])process+=len;else if(soma[i]!==soma[j])attachment++}
 const t=-(x*dx+y*dy)/(len*len),rmin=t>0&&t<1?Math.hypot(x+t*dx,y+t*dy):Math.min(r0,r1);
 function cross(a,b){const lo=Math.min(a,b),hi=Math.max(a,b);for(let k=Math.floor(lo/step+1e-10)+1;k*step<=hi+1e-9;k++){if(k>10000)throw Error("Radial step too small");hits.set(k,(hits.get(k)||0)+1)}}
 if(t>0&&t<1){cross(r0,rmin);cross(rmin,r1)}else cross(r0,r1)
 }}
 for(let j=1;j*step<=maxRadius+1e-9;j++){if(j>10000)throw Error("Radial step too small");radial.push([r.name,cx,cy,j*step,hits.get(j)||0,unit,useSoma?"verified_soma":"centroid_proxy"])}
 rows.push([r.name,area,c.scale?area*units[0]*units[1]:NaN,g.vertices,g.ends,g.junction,g.length,unit,g.junctionClusters,g.count,useSoma?sn:NaN,useSoma&&c.scale?sn*units[0]*units[1]:NaN,useSoma?process:NaN,useSoma?attachment:NaN,fgComponents.length,clipped?"yes":"no"]);}
 const out=result(c,[table("骨架 / Skeleton",["ROI","foreground_px2","foreground_um2","skeleton_pixels","endpoint_pixels","junction_pixels","graph_length","length_unit","junction_clusters","skeleton_components","soma_px","soma_um2","process_graph_length_outside_soma","soma_boundary_edges","foreground_components","touches_roi_boundary"],rows),table("Sholl / 径向交点",["ROI","centroid_x_px","centroid_y_px","radius","edge_crossings","radius_unit","center_source"],radial)],["Isolated single-cell ROIs only for biological morphology; whole field is a network summary. For verified soma mode name the parent ROI cell1 and soma cell1/soma. Manual soma area and process length using edges entirely outside soma; attachments counted separately. No automatic soma or rooted branch orders.","Per-ROI skeleton graph, not shared RGB overlay; diagonal shortcuts suppressed. Radial intersections are graph-edge approximations, tangent/vertex conventions may differ from Fiji. Centroid is proxy, not confirmed soma. Disconnected foreground or ROI-boundary contact requires manual review. Masks are unions across ROIs."],p);out.images.push({name:"Foreground binary mask",width:c.w,height:c.h,data:fgMask},{name:"Skeleton binary mask",width:c.w,height:c.h,data:skMask});return out}
function check(){const P=new Uint8Array(25);P[11]=P[12]=P[13]=10;const f={image:{width:5,height:5,pixelSizeUm:[.5,.5]},pixels:[P],regions:[],params:{ch:0,th:5,step:.5}},o=run(f),a=o.tables[0].rows[0],z=o.tables[1].rows[0],m=run({...f,regions:[{name:"cell",pixels:[11,12,13]},{name:"cell/soma",pixels:[12]}],params:{...f.params,center:"Verified soma ROI / 已核对胞体ROI"}}).tables[0].rows[0];const line=new Uint8Array(25);line[11]=line[12]=line[13]=1;const gl=graph(line,5,5,[.5,1]),anis=graph(line,5,5,[2,1]);const branch=new Uint8Array(49);for(const i of [17,23,24,25,31])branch[i]=1;const gb=graph(branch,7,7,[1,1]);const edgeP=new Uint16Array(25);edgeP[0]=edgeP[1]=10;const clipped=run({image:f.image,pixels:[edgeP],regions:[{name:"edge",pixels:[0,1]}],params:f.params}).tables[0].rows[0];return [test("area",a[1],3),test("endpoints",a[4],2),test("length",a[6],1),test("center",z[1],2),test("crossings",z[4],2),test("manual soma area",m[10],1),test("attachments",m[13],2),test("outside length",m[12],0),test("foreground mask",o.images[1].data.reduce((s,v)=>s+(v===255),0),9),test("skeleton mask",o.images[2].data.reduce((s,v)=>s+(v===255),0),9),test("foreground components",a[14],1),test("anisotropic graph length",anis.length,4),test("scaled graph length",gl.length,1),test("branch endpoints",gb.ends,4),test("branch junction",gb.junction,1),test("branch graph components",gb.count,1),test("edge ROI warning",Number(clipped[15]==="yes"),1)]}