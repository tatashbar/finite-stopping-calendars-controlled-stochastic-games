#!/usr/bin/env node
"use strict";
const assert = require("node:assert/strict");

// Controller i and inspector l have 2 Continue labels each; j only 1.
// State sign unit and transition denominator 8.
// b=1,T adds 1 to the positive-state numerator.
const transPlus = (sign,b,T,push) => (sign>0?5n:3n)+BigInt(b*T*push);
for (const s of [-1,1]) for (let b=0;b<2;b++) for(let T=0;T<2;T++) {
  const w=transPlus(s,b,T,1);
  assert(w>=2n && 8n-w>=2n);
}
for(let a=0;a<2;a++) for(let b=0;b<2;b++)
  assert(5+a-(3+b)>=1 && 5+a-(3+b)<=3);

// e=1/E dyadic. Initial driver hazard 1/(16E).
function run(E,L,push,exactCompletion=false) {
  const M=16n*BigInt(E), D=8n*M;
  let times=[], h=1n;
  for (;;) {
    const n=Number((2n*M+h-1n)/h);
    times.push(...Array(n).fill(h));
    if(8n*h>=M) break;
    h*=2n;
  }
  const lastOrdinary=1+(times.length-1)*L, H=lastOrdinary+(exactCompletion?1:0);
  let denom=1n, I=[0n,0n], J=[0n,0n]; // i and l best responses.
  let neverN=1n,neverD=1n;
  for (let t=H;t>=1;t--) {
    const finalSure=exactCompletion&&t===H;
    const active=finalSure||(t-1)%L===0;
    const h=finalSure?M:active?times[(t-1)/L]:0n;
    const nextI=[],nextJ=[];
    for (const x of [-1,1]) {
      const a=transPlus(x,0,0,push);
      const b=transPlus(x,1,active?1:0,push);
      const evI=r=>r*I[1]+(8n-r)*I[0];
      const b0=evI(a), b1=evI(b);
      const wI=(M-h)*(b0>b1?b0:b1)+8n*h*BigInt(x)*denom;
      nextI.push(wI>0n?wI:0n);
      const waitL=(M-h)*(a*J[1]+(8n-a)*J[0]);
      const stopL=8n*h*denom;
      nextJ.push(waitL>stopL?waitL:stopL);
    }
    if(active) { neverN*=M-h; neverD*=M; }
    denom*=D; I=nextI; J=nextJ;
  }
  const iN=I[0]+I[1], lN=J[0]+J[1], den=2n*denom, en=BigInt(E);
  assert(neverN*en <= neverD);
  if(exactCompletion) assert.equal(neverN,0n);
  assert(lN*en <= den);
  if (push && L===1) {
    assert(iN*en > den, "dense controlled schedule should fail epsilon regret");
  } else {
    assert(iN*en <= den, "cooled or autonomous schedule should meet epsilon regret");
  }
  // Decimal display only; all comparisons above use integers.
  const decimal=(n,d)=>Number((1000000000n*n)/d)/1000000000;
  return {L,H,active:times.length+(exactCompletion?1:0),TV:decimal(neverN,neverD),jRegret:decimal(neverN,neverD),
          iBR:decimal(iN,den),lBR:decimal(lN,den),push};
}
for (const E of [16,32]) {
  let L=1;
  for (let m=1;m<4*E;m*=4) L++;
  assert(4**(L-1)>=4*E);
  console.log(JSON.stringify({epsilon:"1/"+E,cooled:run(E,L,1),exactCooled:run(E,L,1,true),
                              denseControlled:run(E,1,1),denseAutonomous:run(E,1,0)}));
}
console.log("PASS marked TV and all three regrets, including zero-Never exact completion (driver BR = 0).");
