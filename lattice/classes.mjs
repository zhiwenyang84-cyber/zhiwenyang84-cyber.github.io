// Exact classification of the eventual diagonal failure set for integer widths.
// This enumerates the arithmetic criteria, independently of the integrals.
function floorRoot(n) {
  let x=Math.floor(Math.sqrt(n));
  while((x+1)*(x+1)<=n)x++;
  while(x*x>n)x--;
  return x;
}
function label(h) {
  // 2,5,10,13 suffice by the finite cutoff proved in Part II.
  let t=floorRoot(2*h*h),lo=true,hi=true;
  for(let j of [5,10,13]){
    let k=floorRoot(j*h*h);
    if(2*k*k<j*t*t)lo=false;
    if(2*(k+1)*(k+1)>j*(t+1)*(t+1))hi=false;
  }
  if(!lo&&!hi)return 'all';
  if(!lo&&hi&&t%2===1&&2*(h-1)*(h-1)>(t-1)*(t-1))return 'pell';
  return 'finite';
}
function tabulate(max){
 if(!Number.isInteger(max)||max<1||max>10000000)throw RangeError("unsupported width bound");
 let counts={all:0,pell:0,finite:0},first={all:[],pell:[],finite:[]},table=[];
 for(let h=1;h<=max;h++){
   let c=label(h);
   counts[c]++;
   if(first[c].length<10)first[c].push(h);
   if([100,1000,10000,100000,1000000,10000000].includes(h)) table.push([h,counts.all,counts.pell,counts.finite]);
 }
 return {counts,first,table};
}

const {first,table}=tabulate(1000000);
console.log("H,cofinite,pell,finite");
for (let row of table)console.log(row.join(","));
console.error("First examples",first);
