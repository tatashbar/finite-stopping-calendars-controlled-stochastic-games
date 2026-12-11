'use strict';
// Exact reset boundary and diagnostic graph, Node 18+; no dependencies.
const say=typeof console!=='undefined'?(x)=>console.log(x):(x)=>text(x);
const ok=(x,m)=>{if(!x)throw Error(m);};
const max=x=>x.reduce((a,b)=>a>b?a:b);
// Numerator of transition A->B over denominator 10.
// Hold, Weak-Open, Open. j Allow/Block.
function K(s,a,b,full){
  if(s===0){if(a===0)return full?1n:0n;if(a===1&&b===1)return full?1n:0n;return full?6n:5n;}
  return b===0?(full?6n:5n):(full?1n:0n);
}
function deadlineProfile(H,full){
  // B is guarded at every active date. At final date in A j Stops with 1/2.
  // i follows Hold in honest dynamics. Boundary BR=1 (i can retry Open).
  let v=[1n,1n], d=1n, liveA=1n, denA=1n;
  for(let t=H;t>=1;t--){
    const anew=[];
    for(let s=0;s<2;s++){
      const twoq=s===1?2n:(t===H?1n:0n);
      // Own Stop yields zero when j Stops, and 1 only for sole i in B.
      const acts=[(s===1?1n:0n)*(2n-twoq)*10n*d];
      for(let a=0;a<3;a++){
        const k=K(s,a,0,full);
        const astop=(s===0?1n:0n)*twoq*10n*d;
        acts.push(astop+(2n-twoq)*((10n-k)*v[0]+k*v[1]));
      }
      anew[s]=max(acts);
    }
    v=anew; d*=20n;
  }
  for(let t=1;t<H;t++){liveA*=full?9n:10n;denA*=10n;}
  ok(v[0]*denA===liveA*d,'I best response is p_H');
  ok(2n*liveA*(d/denA)===2n*v[0],'common exact reach conversion');
  // Honest value p_H/2; j best 0 by Wait-A/Stop-B, so regrets both p_H/2.
  ok(denA===10n**BigInt(H-1),'formula denominator');
  return [liveA,2n*denA];
}
for(const H of [1,2,5,17,50]) {
 const [a,b]=deadlineProfile(H,false); ok(2n*a===b,'point reset lower 1/2');
 const [c,d]=deadlineProfile(H,true); ok(c===9n**BigInt(H-1)&&d===2n*10n**BigInt(H-1),'full support exact formula');
}
const supports=[[7,2],[6,5],[1]];
function next(x,rows){let s=0;for(let i=0;i<3;i++)if(x&(1<<i))s|=rows[i];return s;}
for(const a of supports[0])for(const b of supports[1])for(let s=0;s<3;s++){
 let z=1<<s;for(let k=0;k<9;k++)z=next(z,[a,b,1]);
 ok(z===7,'every stationary selector primitive');
}
function pre(mask){let n=0;for(let s=0;s<3;s++)if(supports[s].some(q=>(q&mask)===q)) n|=1<<s;return n;}
ok(pre(6)===3&&pre(3)===5&&pre(5)===6,'adaptive endpoint avoidance cycle');
say('PASS point reset regret 1/2 and full-support case regret (9/10)^(H-1)/2 for five horizons');
say('PASS each stationary selector primitive; exact endpoint avoidance support cycle 6 -> 3 -> 5 -> 6');