"use strict";
// Explicit field-level records only; never infer biological IDs from filenames.
function summarize(rows, mode="mean") {
 if(!["mean","ratio"].includes(mode)||!Array.isArray(rows)||!rows.length)throw Error("Invalid input");
 const fields=new Set(),samples=new Map();
 for(const r of rows){
  for(const k of ["group","sample","field"])if(typeof r[k]!=="string"||!r[k].trim())throw Error("Missing "+k);
  if(!["include","exclude"].includes(r.qc))throw Error("Explicit QC decision required");
  const key=JSON.stringify([r.sample,r.field]);if(fields.has(key))throw Error("Duplicate field");fields.add(key);
  if(!samples.has(r.sample))samples.set(r.sample,{group:r.group,sample:r.sample,included:0,excluded:0,sum:0,den:0});
  const s=samples.get(r.sample);if(s.group!==r.group)throw Error("Sample assigned to multiple groups");
  if(r.qc==="exclude"){if(typeof r.reason!=="string"||!r.reason.trim())throw Error("Exclusion reason required");s.excluded++;continue;}
  if(mode==="mean"){if(!Number.isFinite(r.value))throw Error("Invalid field value");s.sum+=r.value;s.den++;}
  else{if(!Number.isFinite(r.numerator)||!Number.isFinite(r.denominator)||r.denominator<=0||r.numerator<0||r.numerator>r.denominator)throw Error("Invalid proportion");s.sum+=r.numerator;s.den+=r.denominator;}
  s.included++;
 }
 return Array.from(samples.values(),s=>({group:s.group,sample:s.sample,included_fields:s.included,excluded_fields:s.excluded,value:s.den?s.sum/s.den*(mode==="ratio"?100:1):null}));
}
if(typeof module!=="undefined")module.exports={summarize};
