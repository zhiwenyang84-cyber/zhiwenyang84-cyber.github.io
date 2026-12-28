"use strict";
// Paper IV, Theorem 2. Use integer square roots even at large lengths.
function floorSqrt(a) {
  if (a < 0n) throw new RangeError("Negative argument");
  if (a < 2n) return a;
  let x = 1n << BigInt(Math.ceil(a.toString(2).length/2));
  for (;;) {
    const next = (x + a/x)/2n;
    if (next >= x) return x;
    x = next;
  }
}
function countFive(n) {
  if (n < 5n) throw new RangeError("Length must be at least five");
  const k = floorSqrt(10n*n*n);
  const residue = [0n,1n,2n,4n,5n,6n,8n,10n,11n,13n][Number(k%10n)];
  const lo = 15n*(k/10n) + residue - BigInt(n===7n);
  const hi = 4n*(floorSqrt(2n*n*n)+1n);
  return {lo,hi};
}
if (typeof document !== "undefined") {
  const form=document.getElementById("five-form"), field=document.getElementById("length");
  const result=document.getElementById("answer");
  function show() {
    const v=field.value.trim();
    if (!/^[0-9]{1,60}$/.test(v) || BigInt(v)<5n) {
      result.textContent="请输入不小于 5 的整数，限 60 位。";
      return;
    }
    const n=BigInt(v),{lo,hi}=countFive(n);
    result.textContent=n+" × 5　最少 "+lo+" 点，最多 "+hi+" 点。"+(n===7n?"这是斜率 1/3 无法达到最小值的唯一长度。":"最小值由斜率 1/3 达到，最大值由斜率 1 达到。");
  }
  form.addEventListener("submit",event=>{event.preventDefault();show()});
  field.addEventListener("input",show);
  form.querySelectorAll("[data-n]").forEach(b=>b.addEventListener("click",()=>{field.value=b.dataset.n;show()}));
  show();
}
if (typeof module !== "undefined") module.exports={floorSqrt,countFive};
