"use strict";
const fs=require("node:fs"),path=require("node:path"),vm=require("node:vm"),assert=require("node:assert/strict");
const fixtures=[["bodipy-lipid-analysis.js",{"ch":0,"mode":"Lipid load / 脂质负荷","tm":"Fixed raw / 固定原始阈值","th":5,"bgm":"Typed raw / 输入原始值","bg":2,"min":1,"max":100,"edge":false,"ceiling":0},3,3,[[0,0,0,0,10,0,0,0,0]],[[0,0,2,1],[0,0,3,11.11111111111111],[0,0,7,-8]]],["filipin-cholesterol.js",{"ch":0,"method":"Fixed raw / 固定原始阈值","threshold":5,"backgroundMode":"Typed raw / 输入值","background":2,"ceiling":0},3,3,[[0,0,0,0,10,0,0,0,0]],[[0,0,2,1],[0,0,7,-8]]],["iba1-cd68.js",{"a":0,"b":1,"ta":5,"tb":5,"bg":2},2,2,[[10,10,0,0],[20,0,20,0]],[[0,0,4,1],[0,0,8,8]]],["iba1-abeta.js",{"a":0,"b":1,"ta":5,"tb":5,"bg":2,"radius":2},2,2,[[10,10,0,0],[20,0,20,0]],[[0,0,4,1]]],["tandem-lc3.js",{"r":0,"g":1,"rt":5,"gt":5,"min":1,"max":10,"overlap":0.5,"split":false,"sep":4},5,1,[[10,0,10,0,10],[10,0,0,0,10]],[[0,0,1,2],[0,0,2,1]]],["nuclear-cytoplasmic-precision.js",{"nuc":0,"cell":1,"sig":2,"nt":5,"ct":5,"min":1,"bg":2,"edge":false,"split":false,"sep":4},5,5,[[0,0,0,0,0,0,0,0,0,0,0,0,20,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,20,20,20,0,0,20,20,20,0,0,20,20,20,0,0,0,0,0,0],[0,0,0,0,0,0,12,12,12,0,0,12,22,12,0,0,12,12,12,0,0,0,0,0,0]],[[1,0,6,2]]],["microglia-morphology.js",{"ch":0,"th":5,"step":0.5},5,5,[[0,0,0,0,0,0,0,0,0,0,0,10,10,10,0,0,0,0,0,0,0,0,0,0,0]],[[0,0,1,3],[1,0,4,2]]]];
fixtures.push(...[["live-dead.js",{"n":0,"d":1,"nt":5,"dt":5,"min":1,"edge":false},5,1,[[10,0,10,0,10],[20,0,0,0,20]],[[0,0,1,3],[0,0,2,2],[0,0,4,66.66666666666667]]],["gamma-h2ax.js",{"n":0,"f":1,"nt":5,"ft":5,"nm":1,"min":1,"max":2,"pan":90,"edge":false},9,1,[[10,10,10,10,10,0,10,10,10],[20,0,0,0,20,0,20,20,20]],[[0,0,3,1],[0,0,4,2],[0,0,5,2]]],["lysotracker.js",{"ch":0,"th":5,"bg":2,"min":1,"max":10,"edge":false},5,1,[[10,10,0,0,20]],[[0,0,4,30],[0,0,6,60],[0,0,8,2]]],["mitotracker-network.js",{"ch":0,"th":5,"min":1,"edge":false},3,3,[[10,0,0,0,10,0,0,0,10]],[[0,0,5,1.4142135623730951],[0,0,9,1],[0,0,11,2]]]]);
let checks=0;
for(const [filename,params,w,h,arrays,expectations] of fixtures){
 const src=fs.readFileSync(path.join(__dirname,"..","addons",filename),"utf8");
 const run=new vm.Script(src+"\n; run").runInNewContext({}, {timeout:5000});
 const input={image:{width:w,height:h,pixelSizeUm:[0.5,0.5]},pixels:arrays.map(x=>Uint16Array.from(x)),regions:[],params};
 const out=run(input);assert.ok(out&&out.tables&&out.images,filename);
 for(const table of out.tables){assert.ok(table.columns.length>0);for(const row of table.rows)assert.equal(row.length,table.columns.length,filename+" column mismatch");}
 for(const image of out.images)assert.equal(image.data.length,3*w*h,filename+" RGB length");
 for(const [ti,ri,ci,expected] of expectations){const actual=out.tables[ti].rows[ri][ci];assert.ok(Number.isFinite(actual)&&Math.abs(actual-expected)<1e-8,filename+" expected "+expected+" got "+actual);checks++;}
 console.log("PASS integration",filename,expectations.length,"reference assertions + output shapes");
}
console.log("PASS",fixtures.length,"add-ons",checks,"independent fixture assertions (not real-image validation)");
