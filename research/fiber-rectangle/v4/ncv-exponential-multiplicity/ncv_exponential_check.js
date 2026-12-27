const chain=n=>Array.from({length:n-1},(_,i)=>[i,i+1]);
const A12=[...chain(7),[5,7],[4,8],[3,9],[9,10],[1,11]];
const B12=[...chain(7),[5,7],[4,8],[8,9],[8,10],[2,11]];

function cone(E) {
 const edges=[...E,...Array.from({length:12},(_,v)=>[12,v])],deg=new Uint8Array(13),roots=Array.from({length:13},(_,v)=>v),out=new Map();
 function root(v){while(roots[v]!==v)v=roots[v];return v}
 function go(i,e,a){
  if(i===edges.length){const key=[e,a,deg[12]].join();out.set(key,(out.get(key)||0)+1);return;}
  go(i+1,e,a);
  const [u,v]=edges[i],x=root(u),y=root(v);
  if(deg[u]===2||deg[v]===2||x===y)return;
  const da=(deg[u]===0)+(deg[v]===0);deg[u]++;deg[v]++;roots[y]=x;
  go(i+1,e+1,a+da);
  roots[y]=y;deg[u]--;deg[v]--;
 }
 go(0,0,0);return out;
}
function cycleInventory(n,E){
 const a=Array.from({length:n},()=>[]);for(const [u,v] of E){a[u].push(v);a[v].push(u)}
 const out=Array(n+1).fill(0);
 for(let s=0;s<n;s++){
  function visit(v,seen,len){for(const u of a[v]){if(u===s&&len>=3)out[len]++;if(u>s&&!(seen>>u&1))visit(u,seen|(1<<u),len+1);}}
  visit(s,1<<s,1);
 }
 return out.slice(3).map(x=>x/2);
}
const E=[A12,B12], C=E.map(cone), inventory=E.map(e=>cycleInventory(13,[...e,...Array.from({length:12},(_,v)=>[12,v])]));
const sort=a=>JSON.stringify([...a.entries()].sort(([x],[y])=>x<y?-1:x>y?1:0));
if(sort(C[0])!==sort(C[1])||String(inventory[0])!==String(inventory[1]))throw Error("cone mismatch");
const counts=C.map(c=>[...c.values()].reduce((a,b)=>a+b,0));
function blockChain(word){
 const m=word.length, out=new Map();
 for(let s=0;s<1<<m;s++){
  const b=new Uint8Array(m);let nEdges=0;
  // Bit 0 is the marker edge. Bit j>=1 joins hubs j-1 and j.
  for(let j=0;j<m;j++)if(s>>j&1){b[j]++;if(j)b[j-1]++;nEdges++;}
  let p=new Map([[[nEdges,s&1].join(),1n]]);
  for(let j=0;j<m;j++){
   const q=new Map();
   for(const [x,u] of p){
    const [e,a]=x.split(",").map(Number);
    for(const [y,v] of C[word[j]]){
     const [f,h,d]=y.split(",").map(Number);
     if(d+b[j]>2)continue;
     const k=[e+f,a+h+Number(!d&&!!b[j])].join();
     q.set(k,(q.get(k)||0n)+u*BigInt(v));
    }
   }
   p=q;
  }
  for(const [k,u] of p)out.set(k,(out.get(k)||0n)+u);
 }
 return new Map([...out].map(([k,v])=>[k,String(v)]));
}
const ref=blockChain([0,0,0,0]), test=sort(ref);
for(let i=1;i<16;i++)if(sort(blockChain([0,1,2,3].map(j=>i>>j&1)))!==test)throw Error("chain mismatch");
if(counts.some(x=>x!==67239)||C.some(x=>x.size!==95)||ref.size!==581)throw Error("unexpected certificate totals");
console.log(JSON.stringify({cone_linear_forests:counts,cone_nonzero_coefficients:C.map(x=>x.size),cycle_lengths:[3,4,5,6,7,8,9,10,11,12,13],cone_cycle_inventories:inventory,matched_chain_choices:16,chain_nonzero_coefficients:ref.size},null,2));
