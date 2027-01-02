// Exercise the actual HTML program. Run with node test_triangle.cjs.
"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs"), path = require("node:path"), vm = require("node:vm");
const html = fs.readFileSync(path.join(__dirname,"20261230-triangle-energy.html"), "utf8");
const nodes = new Map();
function node(value) {
  return {value,
    addEventListener(name, callback) {this[name] = callback;},
    setAttribute(name, v) {this[name] = v;}};
}
for (const [tag, id] of html.matchAll(/<[^>]*? id="([^"]+)"[^>]*>/g)) {
  assert(!nodes.has(id));
  nodes.set(id, node(tag.match(/ value="([^"]+)"/)?.[1]));
}
const opts = Array.from(html.matchAll(/<button [^>]*data-a="(\d+)"/g),
                         ([, a]) => Object.assign(node(a), {dataset:{a}}));
const $ = id => nodes.get(id);
const code = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)]
               .map(match => match[1]).filter(s => s.includes("function energy("));
assert.equal(code.length, 1);
vm.runInNewContext(code[0], {document:{getElementById:$, querySelectorAll:() => opts}});
assert.equal($("exact").textContent, "1.017891");
assert.deepEqual(opts.map(b => b.value), ["0", "90", "180"]);
for (const b of opts) {
  b.click();
  assert.equal($("phase").value, b.value);
  assert.equal(b["aria-pressed"], "true");
}
// Independently solve the depressed cubic by the triple-angle identity.
// E=y+1/3,  y^3 - 3(g^2+1/9)y - 2(1/27+g^3 cos(phi))=0.
function direct(g, c) {
  const s = Math.sqrt(g*g+1/9);
  const t = (1/27 + g**3*c)/(s**3);
  return 1/3 + 2*s*Math.cos(Math.acos(t)/3);
}
const read = key => Number($(key).textContent.replace("−","-"));
let checks = 0;
for (let h = 1; h <= 25; h++) {
  $("hop").value = String(h);
  $("hop").input();
  for (let a = 0; a <= 360; a++) {
    $("phase").value = String(a);
    $("phase").input();
    const g = h/100, c = Math.cos(a*Math.PI/180);
    assert(Math.abs(read("cubic") - 2*g**3*c) < 5.01e-7);
    assert(Math.abs(read("trunc") - (1+2*g*g+2*g**3*c)) < 5.01e-7);
    assert(Math.abs(read("exact") - direct(g,c)) < 5.01e-7);
    assert.equal($("complex").visibility, a%180 === 0 ? "hidden" : "visible");
    checks++;
  }
}
console.log("Triangle controls", opts.length, "buttons and", checks, "points PASS");
