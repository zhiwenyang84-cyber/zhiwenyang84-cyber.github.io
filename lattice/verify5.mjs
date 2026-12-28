// Width 5, 5 <= n <= 28, two restricted checks and the successor table.
// Run node verify5.mjs for the CSV file. Geometric sweep from Z. Yang,
// Lattice point extrema in rotating rectangles of widths one to four,
// https://zhiwenyang84-cyber.github.io/lattice/verify.mjs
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
const f=[0,1,2,4,5,6,8,10,11,13];
const F=k=>15*Math.floor(k/10)+f[k%10];
function residuesAndSuccessors(){
  const pts=[];
  for(let x=0;x<20;x++)for(let y=0;y<15;y++)if((3*x-y)%10===0)pts.push([x,y]);
  check(pts.length===30);
  for(let i=0;i<10;i++){
    let counts=[];
    for(let x0=0;x0<10;x0++)counts.push(pts.filter(([x])=>x>=x0&&x<x0+i).length);
    check(Math.min(...counts)===f[i]);
    check(F(i+67)-f[i]<=101);
  }
  for(let sign of [1,-1]){
    const d=sign===1?[0,3,-4,-1,2,-5,-2,1,-6,-3]:[0,-3,-6,1,-2,-5,2,-1,-4,3];
    pts.sort(([x,y],[xx,yy])=>x-xx||sign*(y-yy));
    for(let i=0;i<10;i++){
      let tied=-Infinity;
      for(let k=0;k<15;k++){
        const [x,y]=pts[k], [xx,yy]=pts[k+f[i]];
        check(xx-x<=i);
        if(xx-x===i)tied=Math.max(tied,sign*(yy-y));
      }
      check(tied===d[i]);
      if(d[i]>0)check(d[i]**2<=10-i*i%10);
    }
  }
}
residuesAndSuccessors();
const rows=[];
for(let n=5;n<=28;n++){
  let z=extremes(n,5);
  const K=Number(isqrt(BigInt(10*n*n))),r=Number(isqrt(BigInt(2*n*n)))+1;
  check(z[2]===F(K)-Number(n===7)&&z[3]===4*r);
  rows.push(['all',...z]);
}
const awayLower=extremes(21,5,[[37,121],[43,119]],(m,S)=>40*Math.abs(3*m-S)>3*S+m);
const awayUpper=extremes(10,5,[[19,21]],(m,S)=>21*m<19*S);
check(awayLower[2]===101);
check(awayUpper[3]===56);
rows.push(['away_lower',...awayLower],['away_upper',...awayUpper]);
console.log("domain,n,h,min,max,intervals");
for(const row of rows)console.log(row.join(","));
