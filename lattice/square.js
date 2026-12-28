"use strict";
// Paper V, Theorem 1. No floating-point comparisons on side lengths.
(() => {
  const small = [[0,2],[2,5],[7,13],[12,18],[21,32],[32,41],[40,53],[57,72],[72,89],[96,113],[112,128],[128,149],[162,181],[180,205],[217,242],[242,265],[280,313],[312,338],[338,373],[387,421],[420,450],[476,512],[512,545],[544,584],[605,648],[648,697],[720,761],[760,800],[819,882],[882,925],[924,981],[1008,1058],[1058,1105],[1144,1201],[1200,1250],[1250,1313],[1344,1405],[1404,1465],[1504,1568],[1568,1625],[1624,1700],[1729,1800],[1800,1882],[1920,1985],[1984,2048],[2080,2178],[2178,2248],[2244,2333],[2371,2450],[2450,2529],[2576,2665],[2664,2738],[2738,2836],[2880,2965],[2964,3047],[3107,3200],[3200,3281],[3328,3445],[3432,3528],[3528,3645],[3686,3785],[3784,3881],[3920,4050],[4050,4148]]; // Generated from squares.csv
  const root = typeof document === "undefined" ? require("./width5.js").floorSqrt : floorSqrt;
  const gcd = (a,b) => b ? gcd(b,a%b) : a;
  const scale = 10n**18n;
  const dirs=[];
  for(let a=1;a<=32;a++) for(let b=1;b<=a;b++) {
    const d=a*a+b*b;
    if(d<=1024 && gcd(a,b)===1 && !Number.isInteger(Math.sqrt(d))) dirs.push({a,b,d});
  }
  dirs.sort((v,w) => v.d-w.d);

  function translate(q,a,b,d,sign) {
    const D=BigInt(d), r=Number(q%D), m=q/D;
    // A square of q by q columns has base d*m^2+2*r*m and a remainder square.
    let c=1;
    while ((a*c+b)%d!==0) ++c;
    let count=0;
    for(let j=0;j<r;j++) count+=Number(c*j%d<r);
    let best=count, start=0;
    for(let j=0;j<d-1;j++) {
      count+=Number(c*(j+r)%d<r)-Number(c*j%d<r);
      if(sign*(count-best)>0) {best=count; start=j+1}
    }
    return {value:D*m*m+2n*m*BigInt(r)+BigInt(best), start};
  }

  function large(n,sign) {
    let beta=0n, best, tried=0;
    for (const {a,b,d} of dirs) {
      const D=BigInt(d);
      if (D*beta*beta>16n*scale*scale) break;
      const s=root(D*n*n*scale*scale);
      const raw=s%scale;
      const margin=sign===1 ? scale-raw-1n : raw;
      const lower=2n*margin*scale/(root(D*scale*scale)+1n);
      if(lower>beta) beta=lower;
      const q=s/scale+BigInt(sign===1);
      const cur=translate(q,a,b,d,sign);
      if(!best || BigInt(sign)*(cur.value-best.value)>0n) best={...cur,a,b};
      tried++;
    }
    const ok=beta*32n>=4n*scale && n*beta**3n>=131072n*scale**3n;
    return ok ? {...best,method:"bound",tried,beta} : {method:"outside"};
  }
  function evaluate(n) {
    if (n<1n) throw RangeError("The side must be a positive integer.");
    if (n<=64n) return small[Number(n)-1].map(x=>({value: BigInt(x),method:"sweep"}));
    return [large(n,-1),large(n,1)];
  }
  if(typeof module!=="undefined") module.exports={evaluate};
  if(typeof document==="undefined") return;
  const form=document.getElementById("square-form");
  if(!form) return;
  const field=document.getElementById("square-length"), info=document.getElementById("square-info");
  function display() {
    const v=field.value.trim();
    const valid=/^\d{1,101}$/.test(v)&&BigInt(v)>0n;
    const pair=valid?evaluate(BigInt(v)):[{},{}];
    for (let i=0;i<2;i++){
      const slot=document.getElementById(i?"sq-upper":"sq-lower");
      const m=pair[i];
      slot.querySelector("strong").textContent=m.value==null?"—":m.value.toLocaleString("en-US");
      slot.querySelector("span").textContent= !valid ? "" : m.method==="outside"?"未通过充分条件":m.method==="sweep"?"全部角度区间已枚举":
          "斜率 "+(m.a===1?"1":m.b+"/"+m.a)+"　·　已验证";
    }
    info.textContent=!valid?"请输入 1 至 101 位的正整数。":
      pair[0].method==="sweep"?"本例由精确角度枚举表给出。":
      pair.some(v=>v.method==="outside")?"未通过充分条件的项目不显示数值。此判据不能覆盖所有中等边长。":
      "两项均满足第五篇定理 1 的充分条件，按整数平方根和周期计数求值。";
  }
  form.addEventListener("submit",e=>{e.preventDefault();display()});
  form.querySelectorAll("[data-square]").forEach(el=>el.addEventListener("click",()=>{field.value=el.dataset.square;display()}));
  field.addEventListener("input",display);
  display();
})();
