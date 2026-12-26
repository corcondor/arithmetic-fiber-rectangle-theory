function check(n){
 const e=Array.from({length:n},()=>Array(n).fill(0));let d=0;for(let j=2;j<n;j++)for(let i=1;i<j;i++)e[i][j]=e[j][i]=1<<d++;
 const p=Array.from({length:n},()=>Array(n).fill(0));let q=0;for(let j=1;j<n;j++)for(let i=0;i<j;i++)p[i][j]=p[j][i]=1<<q++;
 const Pmap=new Set(),keys=new Uint8Array(1<<d);
 const checks=n<=7?1<<d:8000;
 for(let idx=0;idx<checks;idx++){
  const x=n<=7?idx:((Math.imul(idx,0x9e3779b1)^(idx*265))>>>0)&((1<<d)-1);
  let P=0,Q=0; const w=n-1,u=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
   if(((x&e[i][j])!==0)^((x&e[i][k])!==0)^((x&e[j][k])!==0)){
      const mask=p[i][j]|p[i][k]|p[j][k];P^=mask;if(k<w)Q^=mask;}
  Pmap.add(P);
  let z=0,b=0;
  // Both parities terms b_{ij} and b_{u,i}, b_{u,j}; the latter
  // are obtained from row parity when only nonanchor pairs are read.
  const M=Array.from({length:n},()=>new Uint8Array(n));const end=n%2?n:n-1, D=n%2?P:Q;
  let key=0,at=0;
  for(let j=2;j<end;j++)for(let i=1;i<j;i++){const y=Number((D&p[i][j])!==0);M[i][j]=M[j][i]=y;key|=y<<at++;M[0][i]^=y;M[0][j]^=y;}
  for(let j=1;j<end;j++)M[j][0]=M[0][j];
  for(let j=2;j<n;j++)for(let i=1;i<j;i++){
   let y;if(!(n%2)&&j===w){y=Number((P&p[u][i])!==0)^M[u][i];key|=Number((P&p[u][i])!==0)<<at++;}
   else y=M[i][j]^M[0][i]^M[0][j];
   z|=y<<b++;
  }
  if(z!==x||at!==d)throw Error("reconstruction failed "+n+" "+x+" "+z);
  if(n<=7&&keys[key]++)throw Error("encoding collision "+n);
 }
 return {n,d,checks,distinctFullParityMatrices:Pmap.size};
}
const data=[3,4,5,6,7,8].map(check);console.log(JSON.stringify(data,null,2));
