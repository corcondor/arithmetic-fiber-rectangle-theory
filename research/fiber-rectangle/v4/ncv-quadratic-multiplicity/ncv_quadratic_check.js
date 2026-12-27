const record = [];
const chain=n=>Array.from({length:n-1},(_,i)=>[i,i+1]);
const core = [...chain(9),[6,9]];
const trees=[
 [12,[...chain(7),[5,7],[4,8],[3,9],[9,10],[1,11]],[...chain(7),[5,7],[4,8],[8,9],[8,10],[2,11]]],
 [13,[...core,[5,10],[10,11],[3,12]],[...core,[4,10],[3,11],[11,12]]]
];
function counts(n,E){
 const out=new Uint32Array(n*n);
 for(let m=0;m<1<<E.length;m++){
  const d=new Uint8Array(n);let e=0;
  for(let i=0;i<E.length;i++)if(m>>i&1){const [a,b]=E[i];d[a]++;d[b]++;e++;}
  if(d.every(t=>t<=2)) out[e*n+d.reduce((a,t)=>a+(t>0),0)-e]++;
 }
 return [...out];
}
function adjacency(n,E){const a=Array.from({length:n},()=>[]); for(const [u,v] of E){a[u].push(v);a[v].push(u)}return a}
function isoCode(n,E){const a=adjacency(n,E);function r(u,p){return "("+a[u].filter(v=>v!==p).map(v=>r(v,u)).sort().join("")+")"}return a.map((_,i)=>r(i,-1)).sort()[0]}
function cycles(n,E){
 const neg=Array.from({length:n},()=>new Int8Array(n));for(const [u,v] of E)neg[u][v]=neg[v][u]=1;
 const out=new Float64Array(n+1);
 for(let s=0;s<n-2;s++){
  const q=n-s-1,lim=1<<q,dp=new Float64Array(2*q*lim),pc=new Int16Array(lim);
  for(let j=0;j<q;j++)dp[2*((1<<j)*q+j)+neg[s][s+1+j]]=1;
  for(let m=1;m<lim;m++){
   pc[m]=1+pc[m&(m-1)];
   for(let j=0;j<q;j++)if(m>>j&1){
    const base=2*(m*q+j),c=neg[s+1+j][s];
    if(pc[m]>=2)out[pc[m]+1]+=dp[base+(c^1)];
    for(let k=0;k<q;k++)if(!(m>>k&1)){
     const b=2*((m|(1<<k))*q+k),f=neg[s+1+j][s+1+k]; dp[b+f]+=dp[base];dp[b+(f^1)]+=dp[base+1];
    }
   }
  }
 }
 return [...out.slice(3)].map(x=>x/2);
}
for(const [n,a,b] of trees){
 const p=counts(n,a),q=counts(n,b),ca=cycles(n,a),cb=cycles(n,b);
 if(String(p)!==String(q)||String(ca)!==String(cb)||isoCode(n,a)===isoCode(n,b))throw Error("failed");
 record.push({n,subsets:1<<(n-1),terms:p.filter(Boolean).length,cycle:ca,canonical:[isoCode(n,a),isoCode(n,b)]});
}
console.log(JSON.stringify(record, null, 2));
