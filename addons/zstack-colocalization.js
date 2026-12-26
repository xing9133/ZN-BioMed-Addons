/* ZN-ADDON
{
  "id": "biomed-zstack-colocalization",
  "name": "Z-Stack三维共定位 / Z-stack colocalization",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Voxel overlap, Pearson and thresholded Manders / 体素交集及相关系数",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Manders et al. J Microsc 1993. doi:10.1111/j.1365-2818.1993.tb03313.x"
  ],
  "method": [
    "Matched voxels within true registered Z stack; raw Pearson; thresholded Manders using nonnegative corrected intensities; intersection volume."
  ],
  "tested": "Synthetic stack fixtures only",
  "needs": {
    "pixels": "stack",
    "channels": 2,
    "regions": 0
  },
  "inputs": [
    {
      "key": "a",
      "label": "A通道 / Channel A",
      "type": "channel",
      "default": 0
    },
    {
      "key": "b",
      "label": "B通道 / Channel B",
      "type": "channel",
      "default": 1
    },
    {
      "key": "ta",
      "label": "A原始阈值 / A threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "tb",
      "label": "B原始阈值 / B threshold",
      "type": "number",
      "default": 100,
      "min": 0
    },
    {
      "key": "ba",
      "label": "A背景 / A background",
      "type": "number",
      "default": 0,
      "min": 0
    },
    {
      "key": "bb",
      "label": "B背景 / B background",
      "type": "number",
      "default": 0,
      "min": 0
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

function run(input){const p=input.params,c=setup(input,[p.a,p.b]);valid(p,["ta","tb","ba","bb"]);const rows=[];
 for(const r of c.regs){const roi=xyMask(r,c);let n=0,a=0,b=0,ab=0,ma=0,mb=0,sa=0,sb=0,cov=0,denA=0,denB=0,numA=0,numB=0;
 for(let z=0;z<c.z;z++)for(let i=0;i<c.n;i++)if(roi[i]){const A=c.a[0][z][i],B=c.a[1][z][i];if(!Number.isFinite(A)||!Number.isFinite(B))throw Error("Nonfinite voxel");n++;const dA=A-ma,dB=B-mb;ma+=dA/n;mb+=dB/n;sa+=dA*(A-ma);sb+=dB*(B-mb);cov+=dA*(B-mb);const ap=A>p.ta,bp=B>p.tb,ac=Math.max(0,A-p.ba),bc=Math.max(0,B-p.bb);if(ap){a++;denA+=ac}if(bp){b++;denB+=bc}if(ap&&bp){ab++;numA+=ac;numB+=bc}if(z===c.section){c.rgb[3*i]=ap?255:0;c.rgb[3*i+1]=bp?255:0}}
 rows.push([r.name,n,a,b,ab,a*c.vol,b*c.vol,ab*c.vol,avg(100*ab,n),avg(100*ab,a),avg(100*ab,b),avg(ab,a+b-ab),sa>0&&sb>0?Math.max(-1,Math.min(1,cov/Math.sqrt(sa*sb))):NaN,avg(numA,denA),avg(numB,denB)])}
 return result(c,[table("3D colocalization / 共定位",["ROI","total_voxels","A_positive","B_positive","intersection_voxels","A_um3","B_um3","intersection_um3","intersection_percent_ROI","A_overlap_percent","B_overlap_percent","Jaccard","Pearson_raw_all_voxels","thresholded_Manders_A","thresholded_Manders_B"],rows)],["Red A, green B, yellow overlap. Pearson across all eligible raw voxels; thresholded Manders A = sum max(A-bgA,0) at A&B-positive voxels / sum max(A-bgA,0) at A-positive voxels, B reciprocal. Undefined denominator stays blank. Not molecular interaction, proximity or engulfment proof; registration, bleed-through and axial sampling require controls. ROI extrusion is not 3D biological segmentation."]) }
function check(){const p={a:0,b:1,ta:5,tb:5,ba:0,bb:0,z:0,extrude:false},f=fixture(2,1,[[[10,20],[0,0]],[[10,0],[20,0]]],p),r=run(f).tables[0].rows[0];return [test("A count",r[2],2),test("B count",r[3],2),test("overlap",r[4],1),test("volume",r[7],.5),test("A overlap",r[9],50),test("Jaccard",r[11],1/3),test("Pearson",r[12],-5/11),test("Manders A",r[13],1/3),test("Manders B",r[14],1/3)]}
