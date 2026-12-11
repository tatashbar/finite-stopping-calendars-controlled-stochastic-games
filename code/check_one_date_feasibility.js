/* Standalone exact arithmetic check of the small two-state example for the finite gapped feasibility test. Not a quantifier-elimination solver and not a proof of the compression theorem. Run with Node. */
"use strict";
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b];}return a;}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero divisor");if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];}
const plus=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const minus=(a,b)=>plus(a,F(-b[0],b[1]));
const times=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
const show=a=>a[1]===1n?a[0].toString():`${a[0]}/${a[1]}`;
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const less=(a,b)=>a[0]*b[1]<b[0]*a[1];
const sum=a=>a.reduce(plus,F(0));
const max=a=>a.reduce((x,y)=>less(x,y)?y:x);
const min=a=>a.reduce((x,y)=>less(y,x)?y:x);
let checks=0;
function ck(p,desc){if(!p)throw Error(desc);++checks;}
const z=F(0),o=F(1);
const P=(s,c1,c2,t)=>s!==t? F(c1===c2?1:3,4):F(c1===c2?3:1,4);
for(let s=0;s<2;++s)for(let c1=0;c1<2;++c1)for(let c2=0;c2<2;++c2)
  ck(eq(plus(P(s,c1,c2,0),P(s,c1,c2,1)),o),"transition row");
const endpoints=[];
for(let s=0;s<2;++s)for(let t=0;t<2;++t)
  endpoints.push(min([P(s,0,0,t),P(s,0,1,t),P(s,1,0,t),P(s,1,1,t)]));
ck(endpoints.every(x=>eq(x,F(1,4))),"adaptive endpoint DP m=1");
const R=(i,s,a,b)=>{
  if(a===2&&b===2)return F(-1);
  if(a===2)return i===0?F(s===0?0:3):F(b);
  if(b===2)return i===0?F(a===0?2:4):F(s===0?1:2);
  throw Error("expected terminal action");
};
const N=[F(-2),F(-1)], actions=[0,1,2];
const truth=[[F(1,2),z,F(1,2)],[F(2,3),z,F(1,3)]];
const law=new Map();
const honest=[z,z];
let survive=z;
for(const a of actions)for(const b of actions){
  const mass=times(truth[0][a],truth[1][b]);
  if(a!==2&&b!==2){survive=plus(survive,mass);continue;}
  law.set(`A:${a}:${b}`,mass);
  for(let i=0;i<2;++i)honest[i]=plus(honest[i],times(mass,R(i,0,a,b)));
}
law.set("Never",survive);
const labelSpec={"A:2:0":F(1,3),"A:0:2":F(1,6),"A:2:2":F(1,6),"Never":F(1,3)};
for(const [ell,mass] of law)ck(eq(mass,labelSpec[ell]||z),"terminal mark "+ell);
ck(eq(sum([...law.values()]),o),"probability normalization");
for(let i=0;i<2;++i)honest[i]=plus(honest[i],times(survive,N[i]));
ck(eq(honest[0],F(-1,2))&&eq(honest[1],F(-1,3)),"honest values");
const B=[max([N[0],R(0,0,2,0),R(0,1,2,0)]),max([N[1],R(1,0,0,2),R(1,1,0,2)])];
for(let s=0;s<2;++s)for(const c of [0,1]){
  ck(eq(R(0,s,2,c),R(0,s,2,0)),"invariant player 1 tail solo");
  ck(eq(R(1,s,c,2),R(1,s,0,2)),"invariant player 2 tail solo");
}
ck(eq(B[0],F(3))&&eq(B[1],F(2)),"exact stationary tail values");
const scores=[[],[]];
for(let i=0;i<2;++i)for(const own of [2,0,1]){
  scores[i].push(sum(actions.map(opp=>{
    const [a,b]=i===0?[own,opp]:[opp,own];
    const cash=(a===2||b===2)?R(i,0,a,b):sum([0,1].map(t=>times(P(0,a,b,t),B[i])));
    return times(truth[1-i][opp],cash);
  })));
}
const expected=[[F(-1,3),F(8,3),F(10,3)],[F(0),F(1),F(3,2)]];
for(let i=0;i<2;++i)for(let j=0;j<3;++j)ck(eq(scores[i][j],expected[i][j]),"deviation Bellman score");
const regrets=scores.map((row,i)=>minus(max(row),honest[i]));
ck(eq(regrets[0],F(23,6))&&eq(regrets[1],F(11,6)),"exact regrets");
ck(eq(plus(labelSpec["A:2:0"],labelSpec["A:2:2"]),truth[0][2]),"positive label law identifies first Stop");
ck(eq(plus(labelSpec["A:0:2"],labelSpec["A:2:2"]),truth[1][2]),"positive label law identifies second Stop");
ck(less(z,labelSpec["A:2:0"])&&less(z,labelSpec["A:0:2"]),"zero unused-label masses force C0 for both");
console.log(JSON.stringify({exact_checks:checks,adaptive_minorization:"m=1, a=1/4",honest:honest.map(show),tail:B.map(show),scores:scores.map(row=>row.map(show)),regrets:regrets.map(show),bounded_horizon:"H=1, exact TV=0 target; no full-horizon exclusion"},null,2));
