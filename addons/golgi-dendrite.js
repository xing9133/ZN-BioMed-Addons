/* ZN-ADDON
{
  "id": "biomed-golgi-dendrite",
  "name": "Golgi树突骨架 / Golgi dendrite skeleton",
  "version": "0.1.0",
  "api": 1,
  "purpose": "2D skeleton length, graph paths and junction candidates / 骨架长度与分支候选",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Assessment of Hippocampal Dendritic Complexity in Aged Mice Using the Golgi-Cox Method. PMC5608494",
    "Zhang and Suen. doi:10.1145/357994.358023"
  ],
  "method": [
    "Threshold a verified isolated neuron ROI, Zhang-Suen thinning and edge graph tracing; topology candidates and lengths."
  ],
  "tested": "Synthetic known-answer fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 1
  },
  "inputs": [
    {
      "key": "ch",
      "label": "原始通道 / Raw channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "pol",
      "label": "目标明暗 / Polarity",
      "type": "choice",
      "options": [
        "Dark / 暗",
        "Bright / 亮"
      ],
      "default": "Dark / 暗"
    },
    {
      "key": "th",
      "label": "原始阈值 / Raw threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小连通面积 / Min component area",
      "type": "number",
      "default": 3,
      "min": 1
    },
    {
      "key": "edge",
      "label": "排除边缘对象 / Exclude edge",
      "type": "check",
      "default": false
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
function paths(g,w,scale){const adj=g.adj,visited=new Set(),rows=[],s=scale||[1,1];const key=(a,b)=>a<b?a+':'+b:b+':'+a;const dist=(a,b)=>Math.hypot((a%w-b%w)*s[0],(Math.floor(a/w)-Math.floor(b/w))*s[1]);function walk(a,b){let prev=a,cur=b,len=dist(a,b),num=1;visited.add(key(a,b));while(adj.get(cur).length===2){const next=adj.get(cur).find(i=>i!==prev);if(visited.has(key(cur,next)))break;visited.add(key(cur,next));len+=dist(cur,next);num++;prev=cur;cur=next}rows.push([a,cur,len,num,a===cur?'loop':adj.get(a).length>=3&&adj.get(cur).length>=3&&num===1?'junction_internal_candidate':'segment'])}for(const [a,ns] of adj)if(ns.length!==2)for(const b of ns)if(!visited.has(key(a,b)))walk(a,b);for(const [a,ns] of adj)for(const b of ns)if(!visited.has(key(a,b)))walk(a,b);return rows}
function run(input){
 const p=input.params,c=setup(input,[p.ch]);valid(p,["th","min"]);if(p.min<1)throw Error("Minimum area must be positive");const [A]=c.arrays,rows=[],segments=[];if(!(input.regions||[]).some(r=>!r.background))throw Error("Draw one ROI per isolated neuron / 绘制独立神经元ROI");
 for(const r of c.regions){const roi=maskFor(r,c),raw=Uint8Array.from(roi,(v,i)=>v&&(p.pol==="Dark / 暗"?A[i]<p.th:A[i]>p.th)?1:0),m=new Uint8Array(c.n);let total=0,area=0,rejected=0;if(!roi.some(Boolean))throw Error('Empty ROI');
  for(const q of components(raw,c.w,c.h)){total+=q.length;if(q.length<p.min||p.edge&&edge(q,roi,c.w,c.h)){rejected++;color(c,q,150,80,0);continue}area+=q.length;for(const i of q)m[i]=1;color(c,q,0,70,0)}
  const sk=thin(m,c.w,c.h);let restored=0;for(const q of components(m,c.w,c.h))if(!q.some(i=>sk[i])){sk[q[Math.floor(q.length/2)]]=1;restored++}const g=graph(sk,c.w,c.h,c.scale);
  for(let i=0;i<c.n;i++)if(sk[i])color(c,[i],g.jmask[i]?255:0,g.jmask[i]?0:255,0);
  const ps=paths(g,c.w,c.scale);let internal=0;for(const a of ps){if(a[4]==="junction_internal_candidate")internal++;segments.push([r.name,...a,c.scale?"um":"px"])}rows.push([r.name,total,area,c.scale?area*c.scale[0]*c.scale[1]:NaN,g.vertices,g.length,c.scale?"um":"px",g.count,g.isolated,g.linear,g.nets,g.ends,g.junction,g.junctionClusters,g.cycles,rejected,restored,ps.length,internal]);
 }
 return result(c,[table("Network / 网络",["ROI","raw_positive_px","accepted_footprint_px","accepted_footprint_um2","skeleton_pixels","skeleton_length","length_unit","skeleton_components","isolated_pixels","unbranched_components","branched_or_loop_components","endpoints","junction_pixels","junction_clusters_8connected","graph_cycle_rank","rejected_components","restored_single_pixel_components","graph_paths","direct_junction_links"],rows),table("Graph paths / 骨架路径",["ROI","start_pixel_index","end_pixel_index","length","edges","path_type","unit"],segments)],["One isolated neuron ROI and dark stain threshold or bright mask. Graph paths link degree-not-two vertices; direct junction links counted separately, not validated biological branches. Soma, spines and crossings may create false branches. Not a 3D reconstruction or rooted branch-order measurement. Use manually traced dendrites and upstream Sholl for radial analysis.","绿色骨架，红色交叉候选；必须核对树突和胞体分离。"],p)
}

function check(){const p={ch:0,th:5,min:1,edge:false,pol:"Dark / 暗"},f=fixture(5,5,[Array.from({length:25},(_,i)=>[2,7,10,11,12,13,14,17,22].includes(i)?0:10)],p,[{name:"neuron",pixels:Array.from({length:25},(_,i)=>i)}]),o=run(f),r=o.tables[0].rows[0];return [test("footprint",r[2],9),test("length",r[5],4),test("endpoints",r[11],4),test("junction cluster",r[13],1),test("paths",r[17],4),test("path length sum",o.tables[1].rows.reduce((s,a)=>s+a[3],0),4),test("bright polarity",run({...f,params:{...p,pol:"Bright / 亮"},pixels:[Uint16Array.from(f.pixels[0],v=>10-v)]}).tables[0].rows[0][5],4)]}
