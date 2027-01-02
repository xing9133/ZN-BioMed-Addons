"use strict";
function parseCSV(text){
 text=text.replace(/^\uFEFF/,"");const rows=[];let row=[],cell="",quoted=false,closed=false;
 for(let i=0;i<text.length;i++){const c=text[i];if(quoted){if(c==='"'){if(text[i+1]==='"'){cell+='"';i++;}else{quoted=false;closed=true;}}else cell+=c;continue;}
 if(c===','||c==='\n'||c==='\r'){row.push(cell);cell="";closed=false;if(c!==','){rows.push(row);row=[];if(c==='\r'&&text[i+1]==='\n')i++;}continue;}
 if(closed)throw Error("Unexpected character after quote");if(c==='"'){if(cell)throw Error("Unexpected quote");quoted=true;}else cell+=c;
 }if(quoted)throw Error("Unclosed quote");if(row.length||cell||closed){row.push(cell);rows.push(row);}
 if(!rows.length)throw Error("Empty CSV");const headers=rows.shift();if(headers.some(x=>!x.trim())||new Set(headers).size!==headers.length)throw Error("Invalid or duplicate header");
 return rows.filter(r=>r.length!==1||r[0]!=="").map(r=>{if(r.length!==headers.length)throw Error("CSV row width mismatch");return Object.fromEntries(headers.map((h,i)=>[h,r[i]]));});
}
function mapFields(rows,mapping,mode){
 const keys=["group","sample","field","qc",...(mode==="ratio"?["numerator","denominator"]:["value"])];
 if(!["mean","ratio"].includes(mode))throw Error("Invalid mode");
 return rows.map(r=>{const out={};for(const k of [...keys,"reason"]){const h=mapping[k];if(k==="reason"&&!h)continue;if(!h||!Object.hasOwn(r,h))throw Error("Missing mapped column "+k);const v=r[h];out[k]=["value","numerator","denominator"].includes(k)?(v.trim()===""?NaN:Number(v)):v.trim();}return out;});
}
function exportCSV(rows,columns){
 const quote=v=>{let s=v==null?"":String(v);if(typeof v==="string"&&/^[\s]*[=+\-@\t\r]/.test(s))s="'"+s;return '"'+s.replace(/"/g,'""')+'"';};
 return "\uFEFF"+[columns.map(quote).join(","),...rows.map(r=>columns.map(k=>quote(r[k])).join(","))].join("\r\n")+"\r\n";
}
if(typeof module!=="undefined")module.exports={parseCSV,mapFields,exportCSV};
