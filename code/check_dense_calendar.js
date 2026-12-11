'use strict';
// No dependencies. node check_dense_calendar.js
// Every assertion compares exact BigInts. Decimal display is floor-truncated only.
const say = typeof console !== 'undefined' ? (x) => console.log(x) : (x) => text(x);
const B = 8192n, L = 16, G = 16, REP = 4;
function ok(c,m){if(!c) throw Error(m);}
function schedule(packed) {
  const a=[];
  for(let g=0;g<G;g++){
    const base=1+(g%3);
    for(let k=0;k<(packed?1:REP);k++){
      for(let type=0;type<2;type++){
        for(let r=0;r<L;r++) a.push({type,r,scale:base*(packed?REP:1)});
      }
    }
  }
  return a;
}
function row(d,s){
  const {type:T,r,scale}=d;
  return {a:T===0?(r+s)%2:(Math.floor(r/2)+1+s)%2,
          b:T===0?(Math.floor(r/3)+s)%2:(r+1)%2,
          p:BigInt(scale*(T===0?1+s+r%2:2+(1-s)+(r%3===0?1:0))),
          q:BigInt(scale*(T===0?2+(1-s)+r%2:1+s+r%2))};
}
const K=(s,a,b)=>BigInt(2+s+a+2*b); // next mark 1 probability K/8
function pay(s,kind,a,b){ // kind 1 A alone, 2 B alone, 3 joint
  return (kind===3?[-s,-1+s]:kind===1?[1+s-2*b,3+2*s+b]:[4-s+2*a,2-2*s+a]).map(BigInt);
}
const N=[-2n,-2n];
const tp=8n*B*B, bp=8n*B;
const abs=x=>x<0n?-x:x;
function max(x){return x.reduce((a,b)=>a>b?a:b);}
function honesty(arr){
  let alive=[1n,0n], d=1n, Y=Array(11).fill(0n);
  for(const r of arr){
    Y=Y.map(x=>x*tp); d*=tp;
    const z=[0n,0n];
    for(let s=0;s<2;s++){
      const {a,b,p,q}=row(r,s), v=alive[s];
      // 0..3 A singleton by (state, B-label), 4..7 B singleton,
      // 8..9 joint by state, 10 Never.
      Y[2*s+b]+=8n*v*p*(B-q);
      Y[4+2*s+a]+=8n*v*(B-p)*q;
      Y[8+s]+=8n*v*p*q;
      const u=v*(B-p)*(B-q), k=K(s,a,b);
      z[0]+=u*(8n-k); z[1]+=u*k;
    }
    alive=z;
  }
  Y[10]=alive[0]+alive[1];
  ok(Y.reduce((a,b)=>a+b,0n)===d,'terminal law does not sum to one');
  const h=[N[0]*Y[10],N[1]*Y[10]];
  for(let s=0;s<2;s++){
    for(let c=0;c<2;c++){
      const x=pay(s,1,0,c), y=pay(s,2,c,0);
      for(let i=0;i<2;i++) h[i]+=x[i]*Y[2*s+c]+y[i]*Y[4+2*s+c];
    }
    const x=pay(s,3,0,0);
    for(let i=0;i<2;i++) h[i]+=x[i]*Y[8+s];
  }
  return {num:Y,den:d,h};
}
function BR(arr){
  const tail=[max([N[0],pay(0,1,0,0)[0],pay(1,1,0,0)[0]]),
              max([N[1],pay(0,2,0,0)[1],pay(1,2,0,0)[1]])];
  ok(tail[0]===2n && tail[1]===2n,'stationary C0-only tail');
  let v=[[tail[0],tail[0]],[tail[1],tail[1]]], d=1n;
  const wins=[new Set(),new Set()];
  for(let t=arr.length-1;t>=0;t--){
    const z=[[],[]];
    for(let s=0;s<2;s++){
      const {a,b,p,q}=row(arr[t],s);
      const cashJoint=pay(s,3,a,b);
      const wa=[8n*d*(q*cashJoint[0]+(B-q)*pay(s,1,a,b)[0])];
      const wb=[8n*d*(p*cashJoint[1]+(B-p)*pay(s,2,a,b)[1])];
      for(let c=0;c<2;c++){
        const ka=K(s,c,b), kb=K(s,a,c);
        // Distinct actual continuation controls evaluated, not treated alike.
        wa.push(8n*d*q*pay(s,2,c,b)[0]+(B-q)*((8n-ka)*v[0][0]+ka*v[0][1]));
        wb.push(8n*d*p*pay(s,1,a,c)[1]+(B-p)*((8n-kb)*v[1][0]+kb*v[1][1]));
      }
      z[0][s]=max(wa); z[1][s]=max(wb);
      wins[0].add(wa.indexOf(z[0][s])); wins[1].add(wb.indexOf(z[1][s]));
    }
    v=z; d*=bp;
  }
  return {num:[v[0][0],v[1][0]],den:d,wins:wins.map(x=>Array.from(x).sort())};
}
// Exact window selection: within each group, old uses U,V repeated REP times;
// new chooses first U and first V, scales all Stop probabilities REP, preserving every
// conditional Continue label at local phase/state. Every first-order homogeneous window
// summary (honest singleton flow, signed controlled optimum, raw and statewise hazards)
// therefore matches its group's old sum, for ANY common exit scalar.
const oldA=schedule(false), newA=schedule(true);
ok(oldA.length===2048 && newA.length===512,'physical horizons');
for(let g=0;g<G;g++){
  let oldRaw=0n,newRaw=0n;
  for(let k=0;k<2*L*REP;k++){
    const d=oldA[g*2*L*REP+k], r=k%(2*L);
    const e=newA[g*2*L+r];
    ok(e.type===d.type && e.r===d.r,'actual first representative');
    for(let s=0;s<2;s++){
      const x=row(d,s), y=row(e,s);
      ok(y.a===x.a && y.b===x.b && y.p===BigInt(REP)*x.p && y.q===BigInt(REP)*x.q,'exact copied/scaled row');
    }
    const a=row(d,0), b=row(d,1); oldRaw+=max([a.p,b.p])+max([a.q,b.q]);
    if(k<2*L){const c=row(e,0), f=row(e,1);newRaw+=max([c.p,f.p])+max([c.q,f.q]);}
  }
  ok(oldRaw===newRaw && 2n*oldRaw<=B,'group raw budget and homogeneous sums');
}
for(let s=0;s<2;s++)for(let a=0;a<2;a++)for(let b=0;b<2;b++)ok(K(s,a,b)>=2n && K(s,a,b)<=6n,'full support');
ok(K(0,0,0)!==K(0,1,0)&&K(0,0,0)!==K(0,0,1),'both controls change transition');
ok(pay(0,2,0,0)[0]!==pay(0,2,1,0)[0]&&pay(0,1,0,0)[1]!==pay(0,1,0,1)[1],'terminal nonstopping labels change payoffs');
const h0=honesty(oldA), h1=honesty(newA), b0=BR(oldA), b1=BR(newA);
ok(h0.den%h1.den===0n&&b0.den%b1.den===0n&&h0.den%b0.den===0n&&h1.den%b1.den===0n,'common exact denominator');
const tv2=h0.num.reduce((x,v,k)=>x+abs(v-h1.num[k]*(h0.den/h1.den)),0n);
ok(100n*tv2<h0.den,'TV < 1/200');
const r0=[], r1=[];
for(let i=0;i<2;i++){
  const db=b1.num[i]*(b0.den/b1.den)-b0.num[i];
  ok(250n*db<b0.den,'each BR increase < 1/250');
  r0[i]=b0.num[i]*(h0.den/b0.den)-h0.h[i];
  r1[i]=b1.num[i]*(h1.den/b1.den)-h1.h[i];
  ok(r1[i]*(h0.den/h1.den)<r0[i],'each exact initial regret decreases');
}
ok(b0.wins[1].join(',')==='0,1,2'&&b1.wins[1].join(',')==='0,1,2','B optimal actions cover Stop and both Continue labels');
function frac(a,b){const n=abs(a)*1000000000n/b;
  return (a<0n?'-':'')+String(n/1000000000n)+'.'+String(n%1000000000n).padStart(9,'0');}
say('PASS 2048 -> 512 controlled physical dates, stationary C0 Continue-only tail');
say('labeled TV='+frac(tv2,2n*h0.den)+'; old/new Never='+frac(h0.num[10],h0.den)+' / '+frac(h1.num[10],h1.den));
say('old/new BR: '+b0.num.map(x=>frac(x,b0.den)).join(', ')+' / '+b1.num.map(x=>frac(x,b1.den)).join(', '));
say('old/new regret: '+r0.map(x=>frac(x,h0.den)).join(', ')+' / '+r1.map(x=>frac(x,h1.den)).join(', '));
say('B optimal-action codes on both calendars: '+b0.wins[1].join(',')+' / '+b1.wins[1].join(',')+' (0=Stop,1=C0,2=C1)');
