// Run the same code as the two controls, using an in-memory document.
"use strict";
const assert=require("node:assert/strict"), vm=require("node:vm");
const page=require("node:fs").readFileSync(require("node:path").join(__dirname,"20261229-tour-ising.html"),"utf8");
const nodes=new Map();
for(const [,key] of page.matchAll(/ id="([^"]+)"/g)){
  assert(!nodes.has(key));
  nodes.set(key,{setAttribute(n,v){this[n]=v;}});
}
function get(id){assert(nodes.has(id),id);return nodes.get(id);}
for(const [,key,,v] of page.matchAll(/id="(p|g)" ([^>]+?)value="([^"]+)"/g))get(key).value=v;
const js=page.match(/<script>([\s\S]*?)<\/script>/)[1];
const context=vm.createContext({document:{getElementById:get},console,assert});
vm.runInContext(js,context,{filename:"20261229-tour-ising.html",timeout:10000});
const tests=`
let rp=0, ep=0, pages=0;
for(let i=0;i<2;i++){
  $(i?"second":"first").onclick();
  assert.equal(which,i);
  const {A,B}=pairs[which];
  for(let j=0;j<=500;j++){
    let p=j/1000;
    assert(Math.abs(contrast(i,p)-Math.log(prob(A,p)/prob(B,p)))<2e-13);
    if(j===0||j===500)assert.equal(contrast(i,p),0);
    else assert.equal(contrast(i,p)>0,!i||j<=129);
    rp++;
  }
  for(let j=1;j<=400;j++){
    const g=j/200;
    assert(Math.abs(energyDiff(i,g)-g*energyDiff(i,1/g))<2e-12);
    assert.equal(energyDiff(i,g)<0,!i||g<.73479578||g>1/.73479578);
    assert(Math.abs(pLimit(g)-pLimit(1/g))<1e-12);
    ep++;
  }
  $("fair").onclick();
  assert.equal($("rDiff").textContent,"0");
  assert.equal($("ra").textContent,$("rb").textContent);
  $("critical").onclick();
  assert.equal(pLimit(1),.5);
  for(let key of ["small","quarter","half","strong"]){
    $(key).onclick();
    for(let f of ["pGraph","gGraph","aRings","bRings"]){
      let s=$(f).innerHTML;
      assert(s.startsWith("<svg") && s.endsWith("</svg>"));
      assert(!/NaN|Infinity|undefined/.test(s));pages++;
    }
  }
  for(let j of [0,1,500,1000,5000]){
    $("g").value=j/2500;$("g").oninput();
    $("p").value=j/10000;$("p").oninput();
    assert.equal($("po").textContent,(j/10000).toFixed(4));
    assert.equal($("go").textContent,(j/2500).toFixed(4));
    assert(!/NaN|Infinity/.test($("gGraph").innerHTML+$("pGraph").innerHTML));
  }
}
console.log("bias grid",rp,"field grid",ep,"button graphics",pages);
console.log("PASS");
`;
vm.runInContext(tests,context,{filename:"test_chain.cjs",timeout:15000});
