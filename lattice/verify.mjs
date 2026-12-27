// Reproduce all finite checks in Part I. No dependencies. Run with node verify.mjs.
// Slopes are y/x in [0,1]. The grid denominator is increased tenfold until every
// distinct critical root occupies a separated bin. All decisions are exact.
function isqrt(n) {
  if(n<0n) throw Error("negative");
  if(n<2n) return n;
  let a=n,b=(a+1n)/2n;
  while(b<a){a=b;b=(a+n/a)/2n}
  return a;
}
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
const check=(q)=>{if(!q)throw Error("failed assertion")};
function truncDown(p,q){return p>=0n?p/q:-((-p+q-1n)/q)}
function samples(n,h,cuts=[]){
  let roots=new Map(),R=n*n+h*h;
  function add(...a){roots.set(a.join(","),a.map(BigInt))}
  function rat(p,q){
    if(q<0){q=-q;p=-p}
    if(q>0&&p>=0&&p<=q){let d=gcd(p,q);add(p/d,q/d)}
  }
  rat(0,1);rat(1,1);
  for(let [a,b] of cuts) rat(a,b);
  for(let x=0;x*x<=R;x++){
    for(let j=0;x*x+j*j<=R;j++){
      for(let y of (j?[j,-j]:[0])){
        if(!x&&!y) continue;
        rat(-x,y);
        for(let k of [n,h]){
          let a=y*y-k*k,b=2*x*y,c=x*x-k*k;
          if(!a){rat(-c,b);continue}
          let g=gcd(gcd(a,b),c)*Math.sign(a);
          a/=g;b/=g;c/=g;
          let d=b*b-4*a*c;
          if(d<0) continue;
          let z=Number(isqrt(BigInt(d)));
          for(let s of [-1,1]){
            if(z*z===d)rat(-b+s*z,2*a);
            else add(a,b,c,s);
          }
        }
      }
    }
  }
  for(let scale=10000000n;;scale*=10n){
    let bins=[];
    for(let key of roots.values()){
      let [a,b,c,s]=key,v;
      if(key.length===2)v=a*scale/b;
      else{
        let d=isqrt((b*b-4n*a*c)*scale*scale);
        v=truncDown(-b*scale+(s===1n?d:-d-1n),2n*a);
      }
      if(0n<=v&&v<=scale)bins.push(Number(v));
    }
    bins.sort((a,b)=>a-b);
    if(bins.every((v,i)=>!i||v-bins[i-1]>=2)){
      check(1000n*BigInt(n+h)*scale<2n**52n);
      return [Number(scale),bins.slice(0,-1).map(a=>a+1)];
    }
  }
}
function translation(n,h,S,m) {
  let D=BigInt(S)**2n+BigInt(m)**2n;
  let A=Number(isqrt(BigInt(n*n)*D-1n)),B=Number(isqrt(BigInt(h*h)*D-1n));
  let H=Number(isqrt(BigInt(h*h)*D));
  let events=[],count=0;
  // Every point here has norm < sqrt(n^2+h^2), so integer arithmetic
  // below stays exact by the bound on S checked in samples().
  for(let x=-h;x<=n+h;x++){
    let q=Math.floor(m*x/S);
    for(let y=q-2*h;y<=q+2*h;y++){
      let U=S*x+m*y,V=S*y-m*x;
      if(U<=0||U>A||Math.abs(V)>B)continue;
      check(V!==0);
      if(V<0){count++;events.push(2*V)}
      else events.push(2*(V-H)-1);
    }
  }
  let lo=count,hi=count;
  for(let z of events.sort((a,b)=>a-b)){
    count+=z%2?1:-1;
    lo=Math.min(lo,count);hi=Math.max(hi,count);
  }
  return [lo,hi+1];
}
function extremes(n,h,cuts=[],accept=()=>true) {
  let [S,slopes]=samples(n,h,cuts),min=Infinity,max=0,k=0;
  for(let m of slopes){
    if(!accept(m,S))continue;
    let [lo,hi]=translation(n,h,S,m);
    min=Math.min(min,lo);max=Math.max(max,hi);k++;
  }
  check(k>0);return [n,h,min,max,k];
}
function width3(n){
  let P=Number(isqrt(BigInt(5*n*n))),k=Number(isqrt(BigInt(2*n*n)));
  return [P+Math.floor(P/5),Math.ceil(5*(k+1)/2)];
}
const away3=(m,S)=>20*Math.abs(2*m-S)>2*S+m;
const cuts3=[[18,41],[22,39]];
const up=(n,j)=>Number(isqrt(BigInt(j*n*n)))+1;
function width4(n){
  let k=up(n,2);
  return [Math.floor(5*(k-1)/2),3*k+(k*k-2*n*n===1?1:0)];
}
const cuts4=[[19,21]],away4=(m,S)=>21*m<19*S;
function replay(){
 let rows=[];
 for(let h=1;h<=4;h++){
   let upper=[0,80,80,40,34][h];
   for(let n=h;n<=upper;n++){
     let a=extremes(n,h),r=up(n,5);
     let b=h===1?[Math.floor((up(n,2)-1)/2),up(n,2)]:
       h===2?[up(n,2)-1,r+([3,7,8,12].includes(n)||r*r-5*n*n===1?1:0)]:
       h===3?width3(n):width4(n);
     check(a[2]===b[0]&&a[3]===b[1]);
     rows.push(['all',...a]);
   }
 }
 for(let n=4;n<=34;n++){
   let a=extremes(n,4,cuts4,away4);
   check(a[2]>=width4(n)[0]&&a[3]<=3*up(n,2));
   if(n===31)check(a[2]===110);
   if(n===29)check(a[3]===122);
   rows.push(['far',...a]);
 }
 let a=extremes(38,3,cuts3,away3);check(a[2]===104);
 rows.push(['far',...a]);
 return rows;
}

console.log("domain,n,h,min,max,intervals");
for(const row of replay())console.log(row.join(","));
