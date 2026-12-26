/* ZN-ADDON
{
  "id": "biomed-zstack-volume",
  "name": "Z-Stack三维荧光体积 / Z-stack fluorescence volume",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Positive voxel volume and connected candidates / 阳性体素体积及连通对象",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "ImageJ 3D Objects Counter, https://imagej.net/plugins/3d-objects-counter",
    "ImageJ Voxel Counter, https://imagej.net/ij/plugins/voxel-counter.html"
  ],
  "method": [
    "Fixed threshold across Z, calibrated voxel volume, 6-connected candidates; raw and background corrected fluorescence."
  ],
  "tested": "Synthetic stack fixtures only",
  "needs": {
    "pixels": "stack",
    "channels": 1,
    "regions": 0
  },
  "inputs": [
    {
      "key": "ch",
      "label": "原始通道 / Channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "th",
      "label": "阳性原始阈值 / Positive threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "bg",
      "label": "背景原始均值 / Background",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "min",
      "label": "最小三维对象体素数 / Min voxels",
      "type": "number",
      "default": 1,
      "min": 1
    },
    {
      "key": "edge",
      "label": "排除触边对象 / Exclude cut objects",
      "type": "check",
      "default": false
    },
    {
      "key": "z",
      "label": "Z间隔覆盖值(µm,0使用元数据) / Z step override",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "extrude",
      "label": "确认二维ROI沿Z轴外推 / Extrude fixed XY ROI",
      "type": "check",
      "default": false
    }
  ]
}
*/

function setup(input,channels){
 const p=input.params,{width:w,height:h,sections,zStepUm,pixelSizeUm:s}=input.image,n=w*h;
 if(!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1||new Set(channels).size!==channels.length)throw Error("Invalid geometry or channels");
 const a=channels.map(k=>input.pixels[k]);if(a.some(x=>!Array.isArray(x)||x.length<2||x.some(v=>!v||v.length!==n))||a.some(x=>x.length!==a[0].length))throw Error("Open true matching Z-stacks, not projected image/movie / 需要真实Z堆栈");
 const z=a[0].length,N=n*z;if(Number.isInteger(sections)&&sections>0&&sections!==z)throw Error("Stack section count mismatch");if(N>16000000)throw Error("Stack too large for CPU candidate (16M voxel limit); crop first / 请先裁剪");
 if(!Number.isFinite(p.z)||p.z<0)throw Error("Invalid Z interval");const dz=p.z>0?p.z:zStepUm,cal=Array.isArray(s)&&s.length===2&&s.every(v=>Number.isFinite(v)&&v>0)&&Number.isFinite(dz)&&dz>0,vol=cal?s[0]*s[1]*dz:NaN;
 const rs=(input.regions||[]).filter(r=>!r.background);if(rs.length&&!p.extrude)throw Error("2D ROI is not a 3D mask; explicitly enable XY extrusion or remove ROIs / 需确认二维ROI沿Z轴外推");const regs=rs.length?rs:[{name:"Whole stack",pixels:null}],section=Math.max(0,Math.min(z-1,(input.image.section||1)-1));
 return {p,w,h,n,N,z,a,vol,dz,regs,section,rgb:new Uint8Array(n*3)}
}
function xyMask(r,c){const m=new Uint8Array(c.n);if(r.pixels===null)m.fill(1);else for(const i of r.pixels)if(Number.isInteger(i)&&i>=0&&i<c.n)m[i]=1;if(!m.some(Boolean))throw Error("Empty ROI");return m}
function test(name,got,expected,tolerance=1e-9){return {name,got,expected,tolerance}}
function valid(p,keys){if(keys.some(k=>!Number.isFinite(p[k])||p[k]<0))throw Error("Invalid threshold/background")}
function avg(s,n){return n?s/n:NaN}
function result(c,tables,notes){return {tables,notes,used:[{name:"Z interval um",value:Number.isFinite(c.dz)?c.dz:NaN},{name:"Voxel volume um3",value:c.vol},...Object.entries(c.p).filter(([,value])=>typeof value==="number").map(([name,value])=>({name,value}))],images:[{name:"Current section QC / 当前层质控",width:c.w,height:c.h,data:c.rgb}]}}
function table(name,columns,rows){return {name,columns,rows}}
function fixture(w,h,planes,params,regions=[]){return {image:{width:w,height:h,sections:planes[0].length,section:1,pixelSizeUm:[.5,.5],zStepUm:2},pixels:planes.map(x=>x.map(y=>Uint16Array.from(y))),params,regions}}

function run(input){const p=input.params,c=setup(input,[p.ch]);valid(p,["th","bg","min"]);if(p.min<1)throw Error("Minimum volume must be positive");const rows=[],objects=[];
 for(const r of c.regs){const roi=xyMask(r,c),m=new Uint8Array(c.N);let total=0,k=0,s=0,ps=0,accepted=0,acceptedV=0,rejected=0;
 for(let z=0;z<c.z;z++)for(let i=0;i<c.n;i++)if(roi[i]){const v=c.a[0][z][i];if(!Number.isFinite(v))throw Error("Nonfinite voxel");total++;s+=v;if(v>p.th){k++;ps+=v;m[z*c.n+i]=1;if(z===c.section)c.rgb[3*i+1]=210}}
 const queue=new Int32Array(k);for(let i=0;i<c.N;i++)if(m[i]){let tail=1,head=0,edge=false,ss=0;queue[0]=i;m[i]=0;while(head<tail){const j=queue[head++],z=Math.floor(j/c.n),xy=j%c.n,x=xy%c.w,y=Math.floor(xy/c.w);ss+=c.a[0][z][xy];const next=[x>0?j-1:-1,x<c.w-1?j+1:-1,y>0?j-c.w:-1,y<c.h-1?j+c.w:-1,z>0?j-c.n:-1,z<c.z-1?j+c.n:-1];for(const a of next){if(a<0||!roi[a%c.n]){edge=true;continue}if(m[a]){m[a]=0;queue[tail++]=a}}}
 if(tail<p.min||p.edge&&edge){rejected++;for(let j=0;j<tail;j++)if(Math.floor(queue[j]/c.n)===c.section){const xy=queue[j]%c.n;c.rgb[3*xy]=230;c.rgb[3*xy+1]=100}continue}accepted++;acceptedV+=tail;objects.push([r.name,accepted,tail,tail*c.vol,ss/tail-p.bg,Number(edge)])}
 rows.push([r.name,total,k,100*k/total,k*c.vol,total*c.vol,s/total,s/total-p.bg,s-total*p.bg,avg(ps,k)-p.bg,accepted,acceptedV,acceptedV*c.vol,rejected])}
 return result(c,[table("3D volume / 体积",["ROI","total_voxels","positive_voxels","positive_percent","positive_um3","sampled_um3","raw_MFI","corrected_MFI","corrected_IntDen","positive_corrected_MFI","accepted_6connected_objects","accepted_voxels","accepted_um3","rejected"],rows),table("Objects / 三维对象",["ROI","id","voxels","volume_um3","corrected_MFI","touches_boundary"],objects)],["True Z-stack only; variable Z spacing not supported. Positive volume = positive voxels × calibrated x*y*z. XY ROI extrusion is a prism, not a true cell mask. 6-neighbor objects can split diagonally or merge on contact; no 3D watershed. Green current plane positive, orange rejected. Volume burden independent of object filter."]) }
function check(){const p={ch:0,th:5,bg:2,min:1,edge:false,z:0,extrude:false},f=fixture(2,2,[[[10,0,0,0],[10,0,0,20]]],p),r=run(f).tables[0].rows[0];return [test("voxel count",r[2],3),test("volume",r[4],1.5),test("fraction",r[3],37.5),test("MFI",r[6],5),test("corrected integral",r[8],24),test("6 connected objects",r[10],2),test("filter count",run({...f,params:{...p,min:2}}).tables[0].rows[0][10],1),test("volume invariant",run({...f,params:{...p,min:2}}).tables[0].rows[0][4],1.5)]}
