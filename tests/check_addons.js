"use strict";
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const assert = require("node:assert/strict");

const folder = path.join(__dirname, "..", "addons");
const files = fs.readdirSync(folder).filter(n => n.endsWith(".js")).sort();
assert.ok(files.length > 0, "No add-ons found");
const ids = new Set();
let total = 0;
for (const filename of files) {
  const text = fs.readFileSync(path.join(folder, filename), "utf8");
  const head = /^\/\* ZN-ADDON\s+([\s\S]*?)\s*\*\//.exec(text);
  assert.ok(head, filename + ": missing JSON header");
  const meta = JSON.parse(head[1]);
  assert.match(meta.id, /^[a-z][a-z0-9-]*$/);
  assert.match(meta.version, /^\d+\.\d+\.\d+$/);
  assert.equal(meta.api, 1);
  assert.ok(meta.name.includes("/") && /[\u3400-\u9fff]/.test(meta.name), filename + ": bilingual title required");
  assert.ok(!ids.has(meta.id), filename + ": duplicate ID");
  ids.add(meta.id);
  assert.ok(Array.isArray(meta.inputs) && meta.inputs.length <= 20);
  assert.ok(meta.needs && ["frame", "stack", "movie", "series", "none"].includes(meta.needs.pixels));
  const keys = new Set();
  for (const p of meta.inputs) {
    assert.ok(typeof p.key === 'string' && p.key && !keys.has(p.key), filename + ': duplicate/invalid param key');
    assert.ok(['choice','check','channel','number'].includes(p.type), filename + ': invalid parameter type');
    assert.ok(typeof p.label === 'string' && p.label.length > 0, filename + ': missing label');
    if (p.type === 'choice') assert.ok(Array.isArray(p.options) && p.options.includes(p.default), filename + ': invalid choice default');
    if (p.type === 'check') assert.equal(typeof p.default, 'boolean', filename + ': invalid check default');
    if (p.type === 'number' && p.default !== null) {assert.ok(Number.isFinite(p.default), filename + ': invalid numeric default');if(p.min!==undefined)assert.ok(p.default>=p.min);if(p.max!==undefined)assert.ok(p.default<=p.max)}
    if (p.when) assert.ok(keys.has(p.when.key), filename + ': conditional parameter must refer to earlier key');
    keys.add(p.key);
  }
  const script = new vm.Script(text + "\n; check()", {filename});
  const result = script.runInNewContext({}, {timeout: 5000});
  assert.ok(Array.isArray(result) && result.length, filename + ": no checks");
  for (const r of result) {
    assert.ok(typeof r.name === "string");
    assert.ok(Number.isFinite(r.got) && Number.isFinite(r.expected));
    assert.ok(Math.abs(r.got - r.expected) <= r.tolerance, filename + ": " + r.name + " failed: " + r.got + " != " + r.expected);
    total++;
  }
  console.log("PASS", filename, result.length, "known-answer checks");
}
console.log("PASS", files.length, "add-ons,", total, "synthetic checks (real-image validation not included)");
