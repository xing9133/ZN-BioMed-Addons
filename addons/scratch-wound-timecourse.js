/* ZN-ADDON
{
  "id": "biomed-scratch-wound-timecourse",
  "name": "划痕愈合时间序列 / Scratch wound time course",
  "version": "0.1.0",
  "api": 1,
  "purpose": "Matched movie frames, initial area and closure per time point / 时间序列愈合率",
  "author": "ZN-BioMed-Addons contributors",
  "license": "MIT",
  "references": [
    "Suarez-Arnedo et al. PLoS One 2020;15:e0232565. doi:10.1371/journal.pone.0232565"
  ],
  "method": [
    "Select a central gap from a threshold of raw intensity or local standard deviation, calculate area and projected width with QC; inspired by published wound analysis metrics, not a port."
  ],
  "tested": "Synthetic known-answer fixtures only; real-image validation pending",
  "needs": {
    "pixels": "movie",
    "channels": 1,
    "regions": 0
  },
  "inputs": [
    {
      "key": "ch",
      "label": "分析通道 / Channel",
      "type": "channel",
      "default": 0
    },
    {
      "key": "feature",
      "label": "划痕识别方式 / Gap feature",
      "type": "choice",
      "options": [
        "Low texture / 低纹理",
        "Bright / 亮",
        "Dark / 暗"
      ],
      "default": "Low texture / 低纹理"
    },
    {
      "key": "radius",
      "label": "局部纹理半径(px) / Texture radius",
      "type": "number",
      "default": 4,
      "min": 1,
      "max": 20,
      "step": 1,
      "when": {
        "key": "feature",
        "is": "Low texture / 低纹理"
      }
    },
    {
      "key": "tm",
      "label": "阈值方式 / Threshold mode",
      "type": "choice",
      "options": [
        "Fixed / 固定",
        "Otsu preview / 自动预览"
      ],
      "default": "Fixed / 固定"
    },
    {
      "key": "th",
      "label": "原始阈值 / Raw threshold",
      "type": "number",
      "default": 10,
      "min": 0
    },
    {
      "key": "axis",
      "label": "划痕方向 / Scratch axis",
      "type": "choice",
      "options": [
        "Vertical / 纵向",
        "Horizontal / 横向"
      ],
      "default": "Vertical / 纵向"
    },
    {
      "key": "band",
      "label": "中心搜索带宽(%) / Center search band",
      "type": "number",
      "default": 40,
      "min": 1,
      "max": 100
    },
    {
      "key": "minSpan",
      "label": "最小轴向覆盖(%) / Minimum axial span",
      "type": "number",
      "default": 40,
      "min": 0,
      "max": 100
    },
    {
      "key": "minArea",
      "label": "最小候选面积(px²) / Min gap area",
      "type": "number",
      "default": 10,
      "min": 1
    },
    {
      "key": "zero",
      "label": "无阳性候选时允许零面积 / Confirm no candidates as zero",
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
 if(!m.some(Boolean))throw Error('Empty analysis ROI / 空ROI');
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

function otsu(a,roi){let lo=Infinity,hi=-Infinity,n=0;for(let i=0;i<a.length;i++)if(roi[i]){lo=Math.min(lo,a[i]);hi=Math.max(hi,a[i]);n++}
 if(!(hi>lo))return NaN;
 const bins=new Float64Array(256),d=(hi-lo)/256;for(let i=0;i<a.length;i++)if(roi[i])bins[Math.min(255,Math.floor((a[i]-lo)/d))]++;
 let all=0;for(let k=0;k<256;k++)all+=bins[k]*k;
 let count=0,sum=0,best=-1,kbest=0;for(let k=0;k<255;k++){count+=bins[k];sum+=bins[k]*k;if(!count||count===n)continue;const v=count*(n-count)*(sum/count-(all-sum)/(n-count))**2;if(v>best){best=v;kbest=k}}
 return lo+(kbest+1)*d;
}
function foreground(a,roi,p){if(!["Dark / 暗","Bright / 亮"].includes(p.pol)||!["Fixed / 固定","Otsu preview / 自动预览"].includes(p.tm))throw Error("Invalid segmentation mode");
 const t=p.tm==="Fixed / 固定"?p.th:otsu(a,roi);if(!Number.isFinite(t))throw Error("Uniform ROI or invalid threshold; inspect and choose fixed threshold / 均匀图像需人工核对阈值");
 // Both polarities use the same boundary between Otsu classes.
 return {t,m:Uint8Array.from(roi,(v,i)=>v&&(p.pol==="Dark / 暗"?a[i]<t:a[i]>=t)?1:0)};
}

function localSD(a,roi,w,h,r){
 const W=w+1,n=W*(h+1),s=new Float64Array(n),sq=new Float64Array(n),cnt=new Float64Array(n);
 for(let y=1;y<=h;y++){let rs=0,rq=0,rc=0;for(let x=1;x<=w;x++){const i=(y-1)*w+x-1,j=y*W+x;if(roi[i]){rs+=a[i];rq+=a[i]*a[i];rc++}s[j]=s[j-W]+rs;sq[j]=sq[j-W]+rq;cnt[j]=cnt[j-W]+rc}}
 const rect=(b,x0,y0,x1,y1)=>b[y1*W+x1]-b[y0*W+x1]-b[y1*W+x0]+b[y0*W+x0];
 const out=new Float64Array(a.length);for(let i=0;i<a.length;i++)if(roi[i]){const x=i%w,y=Math.floor(i/w),x0=Math.max(0,x-r),x1=Math.min(w,x+r+1),y0=Math.max(0,y-r),y1=Math.min(h,y+r+1),k=rect(cnt,x0,y0,x1,y1),m=rect(s,x0,y0,x1,y1)/k;out[i]=Math.sqrt(Math.max(0,rect(sq,x0,y0,x1,y1)/k-m*m))}
 return out;
}
function gap(input,r,c){
 const p=input.params,A=c.arrays[0],roi=maskFor(r,c);valid(p,["th","radius","band","minSpan","minArea"]);
 if(!["Low texture / 低纹理","Bright / 亮","Dark / 暗"].includes(p.feature)||!["Vertical / 纵向","Horizontal / 横向"].includes(p.axis)||!Number.isInteger(p.radius)||p.radius<1||p.radius>20||p.band<1||p.band>100||p.minSpan>100||p.minArea<1)throw Error("Invalid scratch parameters");
 const vertical=p.axis==="Vertical / 纵向",cross=i=>vertical?i%c.w:Math.floor(i/c.w),along=i=>vertical?Math.floor(i/c.w):i%c.w,axisN=vertical?c.h:c.w;
 let lo=Infinity,hi=-Infinity,n=0;const lines=new Uint32Array(axisN);for(let i=0;i<c.n;i++)if(roi[i]){lo=Math.min(lo,cross(i));hi=Math.max(hi,cross(i));lines[along(i)]++;n++}
 const axisCount=lines.reduce((s,v)=>s+Number(v>0),0),center=(lo+hi)/2,half=(hi-lo+1)*p.band/200;
 const a=p.feature==="Low texture / 低纹理"?localSD(A,roi,c.w,c.h,p.radius):A;
 const {t,m}=foreground(a,roi,{...p,pol:p.feature==="Bright / 亮"?"Bright / 亮":"Dark / 暗"});
 let best=null,candidates=0,foregroundCount=0;
 for(const q of components(m,c.w,c.h)){foregroundCount+=q.length;color(c,q,180,100,0);if(q.length<p.minArea||!q.some(i=>Math.abs(cross(i)-center)<=half))continue;candidates++;if(!best||q.length>best.length)best=q}
 const width=new Uint32Array(axisN);let area=0,span=0,state="review_no_central_gap",usable=false;
 if(best){area=best.length;for(const i of best)width[along(i)]++;span=100*width.reduce((s,v)=>s+Number(v>0),0)/axisCount;state=area/n>=.95?"review_nearly_full_ROI":span<p.minSpan?"review_low_axial_span":candidates>1?"review_multiple_central_candidates":"ok";usable=state==="ok";color(c,best,0,240,0)}
 else if(p.zero&&foregroundCount===0){state="confirmed_no_foreground";usable=true}
 const widths=Array.from(width).filter((_,i)=>lines[i]>0),mean=area/axisCount,sd=Math.sqrt(widths.reduce((s,x)=>s+(x-mean)**2,0)/axisCount),scale=c.scale?(vertical?c.scale[0]:c.scale[1]):NaN;
 return {area,n,span,state,valid:usable,candidates,mean,sd,t,foregroundCount,physical:area*(c.scale?c.scale[0]*c.scale[1]:NaN),widthUm:mean*scale,sdUm:sd*scale};
}
function columns(){return ["ROI","ROI_px","gap_candidate_px","gap_candidate_um2","candidate_area_percent","mean_projected_width_px","mean_projected_width_um","width_SD_px","width_SD_um","axial_coverage_percent","central_candidates","all_foreground_px","threshold","QC_status","usable_for_closure"]}
function row(r,g){return [r.name,g.n,g.area,g.physical,100*g.area/g.n,g.mean,g.widthUm,g.sd,g.sdUm,g.span,g.candidates,g.foregroundCount,g.t,g.state,Number(g.valid)]}
const notes=["Green selected central gap; orange other threshold regions. Low texture uses local population SD in a square ROI-clipped window. Width is projected along image rows/columns, not angle-corrected; rotate/crop consistently. Mean includes zero-width lines. Review multiple candidates, nearly full ROI, and low axial span before reporting.","绿色为候选划痕，橙色为其他阳性区域；请人工核对，不可将识别失败直接视为完全愈合。","Threshold and ROI must be consistent across aligned time points; Otsu is a preview, not a fixed cross-time threshold. Cell proliferation can also contribute to closure."];
function params(){return {ch:0,feature:"Bright / 亮",radius:1,tm:"Fixed / 固定",th:5,axis:"Vertical / 纵向",band:40,minSpan:40,minArea:1,zero:false}}
function image(w,h,x0,x1){return Array.from({length:w*h},(_,i)=>i%w>=x0&&i%w<x1?10:0)}

function run(input){const p=input.params,planes=input.pixels[p.ch];if(!Array.isArray(planes)||planes.length<2)throw Error("Open a registered time-lapse (movie) with at least two frames / 需至少两个配准时间点");
 const rows=[],used=[],series=[],meta=input.time||{},values=(Array.isArray(meta.values)||ArrayBuffer.isView(meta.values))?Array.from(meta.values):[],known=values.length===planes.length&&values.every((v,i)=>Number.isFinite(v)&&(!i||v>values[i-1]))&&meta.unit==="s",time=known?values:planes.map((_,i)=>i+1),unit=known?"s":"frames";
 let display=null;const initial=new Map();const plot=new Map();
 for(let j=0;j<planes.length;j++){const c=setup({...input,pixels:[planes[j]]},[0]);for(let k=0;k<c.regions.length;k++){const r=c.regions[k],g=gap(input,r,c);if(j===0){initial.set(k,g.valid&&g.area>0?g.area:NaN);plot.set(k,{name:r.name,x:[],y:[]})}const a0=initial.get(k),closure=g.valid&&a0>0?100*(a0-g.area)/a0:NaN;rows.push([j+1,time[j],unit,...row(r,g),a0,closure]);used.push({name:r.name+" frame "+(j+1)+" threshold",value:g.t});if(Number.isFinite(closure)){plot.get(k).x.push(time[j]);plot.get(k).y.push(closure)}}if(j===Math.max(0,Math.min(planes.length-1,(input.image.timePoint||1)-1)))display=c;
 if(typeof progress==="function")progress((j+1)/planes.length,"Scratch frame "+(j+1));
 }
 for(const v of plot.values())if(v.x.length===planes.length)series.push(v);
 const out=result(display,[table("Time course / 时间序列",["frame","time","time_unit",...columns(),"baseline_gap_px","closure_percent"],rows)],notes.concat(["Frame 1 must be a valid positive baseline. Same static ROI is reused across frames; registration is required, no automatic alignment. Only complete valid series are plotted."]),p);out.used.push(...used);if(series.length)out.plots=[{title:"Closure / 愈合率",xLabel:unit,yLabel:"Closure (%)",kind:"line",series}];return out}
function check(){const p=params(),f={image:{width:7,height:4,pixelSizeUm:[.5,.5],timePoint:1},pixels:[[Uint16Array.from(image(7,4,1,4)),Uint16Array.from(image(7,4,2,4)),Uint16Array.from(image(7,4,3,4))]],regions:[],params:p,time:{values:[0,3600,7200],unit:"s"}},o=run(f),r=o.tables[0].rows;return [test("baseline",r[0][18],12),test("baseline closure",r[0][19],0),test("second closure",r[1][19],100/3),test("third closure",r[2][19],200/3),test("time seconds",r[2][1],7200),test("plot length",o.plots[0].series[0].x.length,3),test("invalid initial refuses closure",Number.isNaN(run({...f,pixels:[[new Uint16Array(28),...f.pixels[0].slice(1)]]}).tables[0].rows[1][19])?1:0,1)]}
