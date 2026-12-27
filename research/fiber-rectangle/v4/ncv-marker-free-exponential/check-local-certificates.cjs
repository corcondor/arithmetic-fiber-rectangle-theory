// Exact independent check of the finite identities in the accompanying proof.
// Run: node check-local-certificates.cjs
const W=[[[[0,4],[0,5],[0,6],[1,5],[1,6],[1,7],[2,5],[2,7],[3,7],[4,6],[5,7],[6,7]],[[0,4],[0,5],[0,6],[1,5],[1,7],[2,5],[3,6],[3,7],[4,6],[4,7],[5,7],[6,7]]],[[[0,4],[0,5],[0,6],[0,7],[1,4],[1,6],[1,7],[2,5],[2,7],[3,6],[4,7],[5,7]],[[0,4],[0,5],[0,7],[1,4],[1,6],[1,7],[2,5],[3,6],[3,7],[4,6],[4,7],[5,7]]],[[[0,3],[0,4],[0,5],[0,6],[1,4],[1,5],[1,6],[1,7],[2,5],[2,7],[3,6],[3,7],[4,6],[4,7],[5,7],[6,7]],[[0,3],[0,4],[0,5],[0,6],[0,7],[1,4],[1,5],[1,6],[1,7],[2,6],[2,7],[3,5],[3,7],[4,6],[4,7],[5,7]]],[[[0,3],[0,4],[0,5],[0,6],[0,7],[1,4],[1,6],[1,7],[2,5],[2,6],[3,5],[3,6],[3,7],[4,7],[5,7],[6,7]],[[0,3],[0,4],[0,5],[0,6],[0,7],[1,4],[1,7],[2,5],[2,6],[2,7],[3,5],[3,6],[3,7],[4,6],[4,7],[6,7]]]];
const expected=[[[[0,1],[11,12],[21,30],[22,36],[31,56],[32,116],[33,24],[41,83],[42,182],[43,50],[44,1],[51,82],[52,143],[53,24],[61,41],[62,33],[71,4]],[4,4,6,4,1,0]],[[[0,1],[11,12],[21,29],[22,37],[31,56],[32,112],[33,30],[41,80],[42,182],[43,66],[44,3],[51,78],[52,167],[53,46],[61,46],[62,67],[71,12]],[4,5,5,3,1,0]],[[[0,1],[11,16],[21,53],[22,67],[31,142],[32,290],[33,72],[41,300],[42,680],[43,225],[44,9],[51,458],[52,905],[53,220],[61,434],[62,521],[71,180]],[9,18,31,37,27,8]],[[[0,1],[11,16],[21,54],[22,66],[31,148],[32,280],[33,72],[41,299],[42,650],[43,224],[44,10],[51,424],[52,866],[53,230],[61,395],[62,534],[71,186]],[10,20,29,31,24,9]]];
const assert=(x,s)=>{if(!x)throw Error(s);};
const pop=x=>{let y=0;for(;x;x&=x-1)y++;return y;};
function aOf(n,E,complete=false){const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(complete&&i!==j)));for(const [u,v] of E)a[u][v]=a[v][u]=complete?-1:1;return a;}
function recurrence(n,a){
 const B=1<<n, V=Array.from({length:B},()=>Array(n).fill(0)), h=Array(B).fill(0);
 for(let S=1;S<B;S++){
  for(let v=0;v<n;v++)if(S>>v&1){const T=S^(1<<v);V[S][v]=T?V[T].reduce((p,x,u)=>p+a[u][v]*x,0):1;}
  h[S]=V[S].reduce((p,x)=>p+x,0)/2;
 }
 const C=Array(n+1).fill(0);
 for(let r=0;r<n;r++){
  const P=Array.from({length:B},()=>Array(n).fill(0));
  for(let S=1<<r;S<B;S+=1<<(r+1)){
   if(S===(1<<r)){P[S][r]=1;continue;}
   for(let v=r+1;v<n;v++)if(S>>v&1){
    P[S][v]=P[S^(1<<v)].reduce((p,x,u)=>p+a[u][v]*x,0);
    if(pop(S)>=3)C[pop(S)]+=P[S][v]*a[v][r];
   }
  }
 }
 return [h,C];
}
function inventory(n,E){
 const B=1<<n, [h,C]=recurrence(n,aOf(n,E)), F=Array.from({length:B},()=>Array(5).fill(0)), R=Array(100).fill(0);
 F[0][0]=1; R[0]=1;
 for(let S=1;S<B;S++){
  const l=S&-S,b=S^l;
  for(let U=b;U;U=(U-1)&b)
   for(let p=1;p<=4;p++) F[S][p]+=h[U|l]*F[S^(U|l)][p-1];
  for(let p=1;2*p<=pop(S);p++) R[10*(pop(S)-p)+p]+=F[S][p];
 }
 return [R.map((x,i)=>[i,x]).filter(([i,v])=>v),C.slice(3).map(x=>x/2)];
}
function degrees(a){
 const n=a.length,d=Array(n).fill(0),t=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) {if(a[i][j]===-1){d[i]++;d[j]++;}
 for(let k=j+1;k<n;k++)if(a[i][j]*a[i][k]*a[j][k]<0){t[i]++;t[j]++;t[k]++;}}
 return [d,t];
}
for(let i=0;i<4;i++)for(const E of W[i])
 assert(JSON.stringify(inventory(8,E))===JSON.stringify(expected[i]),'inventory '+i);
const base=['15 25 16 36 46 27 37 57','14 25 16 26 36 17 27 37 67'].map(s=>aOf(8,s.split(' ').map(e=>[...e].map(Number)),true));
for(const a of base)assert(recurrence(8,a)[1].slice(3).join()==='0,-12,0,-32,0,48','order eight counts');
assert(degrees(base[0])[1].sort((a,b)=>a-b).join()!==degrees(base[1])[1].sort((a,b)=>a-b).join(),'order eight separation');
const [d1,t1]=degrees(aOf(8,W[0][0],true)),[d2,t2]=degrees(aOf(8,W[0][1],true));
assert(d1.filter(x=>x===1).length===1&&t1[d1.indexOf(1)]===9,'A leaf');
assert(d2.filter(x=>x===1).length===1&&t2[d2.indexOf(1)]===11&&t2.every(t=>t>=9),'B vertex triangle counts');
console.log('PASS: eight block inventories, order-eight cycle sums, and the padding certificate.');

