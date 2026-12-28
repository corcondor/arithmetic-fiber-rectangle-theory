// Run with Node 18+. Execute the actual inline code against a minimal document.
// This checks the computations and event handlers, independent of a renderer.
"use strict";
const fs=require("node:fs"),path=require("node:path"),vm=require("node:vm"),assert=require("node:assert/strict");
const read=f=>fs.readFileSync(path.join(__dirname,f),"utf8");
const page=read("interference.html");
assert.ok(page.startsWith("<!doctype html>"));
const entries=JSON.parse(read("examples.json"));
const json=page.match(/<script id="data" type="application\/json">([^<]+)<\/script>/)[1];
assert.deepEqual(JSON.parse(json),entries);
const nodes=new Map();
for(const match of page.matchAll(/ id="([^"]+)"/g)){
    assert.ok(!nodes.has(match[1]),match[1]);
    nodes.set(match[1],{style:{},value:"",replaceChildren(...items){this.options=items;}});
}
const get=id=>{assert.ok(nodes.has(id),id);return nodes.get(id);};
get("data").textContent=json;
get("g").value=0.1;
get("copies").value=1;
const context=vm.createContext({
    document:{getElementById:get},Option:function Option(text,value){return {text,value};},assert,console
});
const js=page.match(/<script>([\s\S]+?)<\/script>/)[1];
vm.runInContext(js,context,{filename:"interference.html",timeout:5000});
const tests=`
let lengths=0, switches=0, signs=0, levels=0, cases=0;
assert.equal(data.length,14);
for(let id=0;id<data.length;id++){
    change(id);
    let g=data[id];
    let ham=observe(C,x);
    assert.equal(ham.h,g.h);
    assert.equal(ham.b,g.b);
    assert.equal(ham.a,g.a);
    assert.equal($("noCycle").hidden,!!g.h);
    assert.equal(sets.flat().length,new Set(sets.flat().map(c=>c.bits)).size);
    for(let L=3;L<=g.n;L++){
        $("len").value=L;$("len").onchange();
        assert.equal(j,L);
        assert.equal($("yesCycle").hidden,!C.length);
        if(!C.length)continue;
        lengths++;
        const initial=observe(C,x);
        const word=C.map(c=>parity(c.bits&x)).join("");
        for(let v=0;v<g.n;v++){
            let y=x^sw(g,v);
            assert.equal(C.map(c=>parity(c.bits&y)).join(""),word);
            switches++;
        }
        assert.equal(initial.b,C.filter(c=>{
            let s=1;
            for(let k=1;k<c.seq.length;k++){
               const uv=c.seq.slice(k-1,k+1).sort((a,b)=>a-b).join("");
               assert.ok(g.edges.includes(uv));
               if(g.neg.includes(uv))s=-s;
            }
            return s<0;
        }).length);
        $("flipAll").onclick();
        assert.equal(observe(C,x).b,L%2?C.length-initial.b:initial.b);
        $("reset").onclick();assert.equal(x,mask(g));signs++;
        $("tour").value=C.length-1;$("tour").onchange();
        assert.ok($("viewer").innerHTML.includes("<svg"));
        assert.equal(z,C.length-1);
        const {mu,p,b,h}=initial;
        for(let gval of [-.45,-.1,0,.01,.25,.45]){
            $("g").value=gval;$("g").oninput();
            let e=Number($("energy").textContent.replace("−","-"));
            assert.ok(Math.abs(e**2-e+gval*mu-gval*gval)<.000002);
            levels++;
        }
        for(let t of [1,3,30]){
            $("copies").value=t;$("copies").oninput();
            assert.equal($("leak").textContent,pc(1-mu**(2*t)));
            cases++;
        }
    }
    $("next").onclick(); assert.equal(i,(id+1)%data.length);
}
console.log("hosts",data.length,"occupied lengths",lengths,"vertex switches",switches,"negations",signs,"levels",levels,"detection tests",cases);
console.log("PASS");
`;
vm.runInContext(tests,context,{filename:"verification.js",timeout:15000});
