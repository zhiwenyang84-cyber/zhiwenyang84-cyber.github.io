// Lattice sites for two 12-by-4 rectangles. No floating point decisions.
// X=x+y, Y=x-y. In each case X,Y have identical parity.
// The unnormalized long and short coordinates are aX+bY and aY-bX.
// u and v are twice their center values, D the squared scaling factor.
// The box -12..30 contains both disks about the respective centers:
// each radius in (X,Y) is sqrt(2)*sqrt(12^2+4^2)/2 = sqrt(80) < 9.
// Centers in these coordinates are in [8,10] x [1,2].
function rectangle(a,b,u,v,expected) {
  const D=2*(a*a+b*b), inside=[], outside=[];
  for(let X=-12;X<=30;X++) for(let Y=-12;Y<=30;Y++) {
    if((X-Y)%2) continue;
    const U=2*(a*X+b*Y)-u, V=2*(a*Y-b*X)-v;
    const du=12*12*D-U*U, dv=4*4*D-V*V;
    if(du>=0 && dv>=0 && du*dv===0)throw Error('boundary site');
    (du>0 && dv>0 ? inside : outside).push([X,Y,U,V]);
  }
  if(inside.length!==expected)throw Error('incorrect count');
  return {a,b,u,v,D,inside,outside};
}
const cases=[rectangle(1,0,18,3,51),rectangle(34,1,581,85,52)];
console.log("placement,x,y,X,Y");
for(let {b,inside} of cases)for(let [X,Y] of inside)
 console.log([b?"tilted":"diagonal",(X+Y)/2,(X-Y)/2,X,Y].join(","));
