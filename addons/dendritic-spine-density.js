/* ZN-ADDON
{
  "id": "biomed-dendritic-spine-density",
  "name": "树突棘标注密度 / Dendritic spine annotation density",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Verified spine ROIs divided by traced dendrite length / 树突棘人工核对密度",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Comparison of Golgi-Cox and intracellular loading of Lucifer yellow for dendritic spine density and morphology analysis in the mouse brain. PMC9420811"
  ],
  "method": [
    "Named line segments grouped into dendrites; individual verified spine ROIs grouped by matching prefix; calibrated density per 10 micrometers."
  ],
  "tested": "Synthetic known-answer fixtures only",
  "needs": {
    "pixels": "frame",
    "channels": 1,
    "regions": 0,
    "lines": 1
  },
  "inputs": [
    {
      "key": "confirm",
      "label": "已核对树突分段及全部树突棘 / Verify all traces and spines",
      "type": "check",
      "default": false
    }
  ]
}
*/

function test(name,got,expected,tolerance=1e-9){return {name,got,expected,tolerance}}
function run(input){const p=input.params,{width:w,height:h,pixelSizeUm:s}=input.image;if(!p.confirm)throw Error("Verify complete manual tracing and spine annotations / 请核对完整标注");if(!Number.isInteger(w)||!Number.isInteger(h)||w<1||h<1)throw Error("Invalid dimensions");if(!Array.isArray(s)||s.length!==2||!s.every(v=>Number.isFinite(v)&&v>0))throw Error("Physical pixel calibration required / 需要像素标定");
 const groups=new Map(),names=new Set(),lineKeys=new Set(),seen=new Set(),lines=[],objects=[],rgb=new Uint8Array(w*h*3);
 function parse(name,type){const m=String(name).trim().match(/^([^/]+)\/(.+)$/);if(!m||!m[1].trim()||!m[2].toLowerCase().startsWith(type))throw Error("Name format: D1/seg1 or D1/spine1");return m[1].trim()}
 for(const l of input.lines||[]){const g=parse(l.name,"seg");if(names.has(l.name))throw Error("Duplicate annotation name");names.add(l.name);const q=[l.x1,l.y1,l.x2,l.y2];if(!q.every(Number.isFinite)||q[0]<0||q[2]<0||q[0]>w||q[2]>w||q[1]<0||q[3]<0||q[1]>h||q[3]>h)throw Error("Invalid line coordinates");const key=[q.slice(0,2).join(","),q.slice(2).join(",")].sort().join(";");if(lineKeys.has(key))throw Error("Duplicated line segment");lineKeys.add(key);
 const px=Math.hypot(q[2]-q[0],q[3]-q[1]),um=Math.hypot((q[2]-q[0])*s[0],(q[3]-q[1])*s[1]);if(um<=0)throw Error("Zero length segment");if(!groups.has(g))groups.set(g,{px:0,um:0,n:0,segments:0});const a=groups.get(g);a.px+=px;a.um+=um;a.segments++;lines.push([g,l.name,px,um])}
 if(!groups.size)throw Error("Draw and name dendrite lines / 先绘制树突测量线");
 for(const r of (input.regions||[]).filter(r=>!r.background)){const g=parse(r.name,"spine");if(!groups.has(g)||names.has(r.name))throw Error("Unknown dendrite or duplicate spine name");names.add(r.name);const q=[...new Set(r.pixels)].filter(i=>Number.isInteger(i)&&i>=0&&i<w*h);if(!q.length)throw Error("Empty spine ROI");if(q.some(i=>seen.has(i)))throw Error("Overlapping spine annotations");for(const i of q){seen.add(i);rgb[3*i]=255;rgb[3*i+1]=180}groups.get(g).n++;objects.push([g,r.name,q.length,q.length*s[0]*s[1]])}
 const rows=[...groups].map(([g,a])=>[g,a.segments,a.n,a.px,a.um,10*a.n/a.um]);return {tables:[{name:"Spine density / 树突棘密度",columns:["dendrite","segments","spines_annotated","trace_length_px","trace_length_um","spines_per_10_um"],rows},{name:"Trace segments / 测量线",columns:["dendrite","name","length_px","length_um"],rows:lines},{name:"Spine marks / 标注",columns:["dendrite","name","area_px2","area_um2"],rows:objects}],notes:["Manual annotation workflow: lines D1/seg1, D1/seg2; ROIs D1/spine1 etc. Sum non-overlapping trace segments along the same dendrite. Empty spine group = zero only after confirmed complete marking. Exact duplicate lines and overlapping spine masks rejected; partial overlapping traces require manual review. Projected 2D length/density, not 3D; no automatic spine type classification.","按树突分组，黄色为树突棘标注，线段由ZN画线工具保存。必须核对完整且无重复，不能从普通低倍图自动推断棘数量。"],images:[{name:"Spine marks / 棘标记",width:w,height:h,data:rgb}]}}
function check(){const f={image:{width:20,height:10,pixelSizeUm:[.5,1]},params:{confirm:true},lines:[{name:"D1/seg1",x1:0,y1:0,x2:10,y2:0},{name:"D1/seg2",x1:10,y1:0,x2:10,y2:5},{name:"D2/seg1",x1:0,y1:1,x2:2,y2:1}],regions:[{name:"D1/spine1",pixels:[0]},{name:"D1/spine2",pixels:[2]}]},r=run(f).tables[0].rows;let bad=0;try{run({...f,regions:[...f.regions,{name:"D1/spine3",pixels:[2]}]})}catch(e){bad=1}return [test("two segments",r[0][1],2),test("spines",r[0][2],2),test("anisotropic length",r[0][4],10),test("per10",r[0][5],2),test("verified zero",r[1][5],0),test("overlap rejected",bad,1)]}
