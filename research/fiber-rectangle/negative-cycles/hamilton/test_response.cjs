// Run the same code as the two controls, using an in-memory document.
"use strict";
const assert=require("node:assert/strict"), vm=require("node:vm");
const page=require("node:fs").readFileSync(require("node:path").join(__dirname,"20261229-critical-orders.html"),"utf8");
const nodes=new Map();
for(const [,key] of page.matchAll(/ id="([^"]+)"/g)){
  assert(!nodes.has(key));
  nodes.set(key,{setAttribute(n,v){this[n]=v;}});
}
function get(id){assert(nodes.has(id),id);return nodes.get(id);}
for(const [,key,,v] of page.matchAll(/id="(min|ord)" ([^>]+?)value="([^"]+)"/g))get(key).value=v;
const selected={focus(){this.focused=true;},getBoundingClientRect(){return {left:150,right:190};}};
get("map").querySelector=()=>selected;
get("board").getBoundingClientRect=()=>({left:0,right:143,width:143});
get("board").scrollLeft=0;
const js=page.match(/<script>([\s\S]*?)<\/script>/)[1];
const context=vm.createContext({document:{getElementById:get},console,assert});
vm.runInContext(js,context,{filename:"20261229-critical-orders.html",timeout:10000});
const tests=`
let checked=0, reversed=0, strong=0;
assert.equal(table.length,22);
for(let n=0;n<=21;++n){
  assert.equal(table[n].length,24);
  for(let a of table[n])assert(Number.isFinite(+a) && +a!==0);
  for(let m=1;m<=8;++m){
    $("min").value=m;$("min").oninput();
    $("ord").value=n;$("ord").oninput();
    const flag=stable(m,n);
    const entries=table[n].slice(m-1).map(x=>Math.sign(+x));
    const turns=new Set(entries).size;
    assert.equal(flag,n>=4 && turns===1);
    const svg=$("cards").innerHTML, grid=$("map").innerHTML;
    assert(!/NaN|Infinity|undefined/.test(svg+grid));
    assert.equal((svg.match(/<svg /g)||[]).length,4);
    assert.equal((grid.match(/<button /g)||[]).length,176);
    assert.equal((grid.match(/aria-pressed="true"/g)||[]).length,1);
    assert(grid.includes('data-m="'+m+'" data-n="'+n+'" aria-pressed="true"'));
    assert.equal($("answer").textContent.includes("正の下限"),flag);
    const data=[...svg.matchAll(/class="big">([^<]+)</g)].map(a=>Number(a[1].replaceAll('−','-')));
    assert.equal(data.length,2);
    if(flag){
      assert(data[0]*data[1]>0);strong++;
    }else if(n<4){
      assert(Math.abs(data[1])<Math.abs(data[0]));
    }else{
      assert(data[0]*data[1]<0);
      assert.equal(last(n),m+entries.lastIndexOf(-entries.at(-1)));
      reversed++;
    }
    checked++;
  }
}
for(const [i,m,n] of [[1,1,4],[3,3,6],[8,4,8],[0,3,0]]){
  $("case"+i).onclick();
  assert.equal(+$("min").value,m);assert.equal(+$("ord").value,n);
}
$("map").onclick({target:{closest(){return {dataset:{m:"5",n:"8"}};}}});
assert.equal(+$("min").value,5);assert.equal(+$("ord").value,8);
assert($("answer").textContent.includes("正の下限"));
console.log("selections",checked,"uniform bound",strong,"opposite signs",reversed);
console.log("PASS");
`;
vm.runInContext(tests,context,{filename:"test_response.cjs",timeout:15000});
