// Crest–Root curve generator v1. Shared by the web page and Node CLI.
export const VERSION = 'crest-curves-v1';
const WORD = 2 ** 32;
const twists = [-30,-15,-10,-7,-6,-5,-3,-2,-1,1,2,3,5,6,7,10,15,30];
const odd = [-9,-7,-5,-3,-1,1,3,5,7,9];

export function stream(seed) {
  if (!Number.isSafeInteger(seed) || seed < 0 || seed >= WORD) throw Error('Enter a seed from 0 to 4294967295.');
  let state = seed;
  function word() {
    state = (state + 0x9e3779b9) >>> 0;
    let z = Math.imul(state ^ (state >>> 16), 0x85ebca6b);
    z = Math.imul(z ^ (z >>> 13), 0xc2b2ae35);
    return (z ^ (z >>> 16)) >>> 0;
  }
  function pick(n) {
    const end = WORD - WORD % n;
    let z;
    do { z = word(); } while (z >= end);
    return z % n;
  }
  return {word, pick};
}
function multiply(a,b) {
  const out = Array(a.length+b.length-1).fill(0);
  a.forEach((ai,i) => b.forEach((bj,j) => {out[i+j] += ai*bj;}));
  return out;
}
function fourth(a) { const b=multiply(a,a); return multiply(b,b); }
const G = [-2,0,1];
function octic(b,s,a) { return fourth([a-2*b,s,b]).map((v,i)=>v+4*G4[i]); }
const G4 = fourth(G);

function gcd(a,b) {
  while (b) [a,b] = [b,a%b];
  return a<0n ? -a : a;
}
function primitive(p) {
  while (p.length && p.at(-1)===0n) p.pop();
  if (!p.length) return p;
  const content = p.reduce(gcd,0n);
  return p.map(x=>x/content);
}
export function squarefree(f) {
  let a = f.map(BigInt);
  let b = a.slice(1).map((v,i)=>v*BigInt(i+1));
  while (b.length > 1) {
    while (a.length >= b.length) {
      const d=a.length-b.length, l=a.at(-1), m=b.at(-1);
      a=primitive(a.map((v,i)=>m*v-(i>=d?l*b[i-d]:0n)));
    }
    [a,b]=[b,a];
  }
  return b.length===1;
}
export function generate(seed, mode='pell', genus=3) {
  const rng=stream(seed);
  if (mode==='pell') {
    const b=1+rng.pick(6), s=odd[rng.pick(odd.length)], a=rng.pick(41)-20;
    const d=twists[rng.pick(twists.length)];
    return {format:VERSION,seed,attempts:1,model:{family:'pell',field:'Q',H:octic(b,s,a),g:[0,50,-15,1],d}};
  }
  if (mode!=='blind' || !Number.isInteger(genus) || genus<2 || genus>5) throw Error('Choose a genus from 2 to 5.');
  for (let attempts=1;;attempts++) {
    const f=Array.from({length:2*genus+1},()=>rng.pick(17)-8).concat(1);
    if (squarefree(f)) return {format:VERSION,seed,attempts,model:{family:'blind',field:'Q',f}};
  }
}
function sqrt(n) {
  if(n<0n) return null;
  if(n<=1n) return n;
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for (;;) { const y=(x+n/x)>>1n; if(y>=x) return x*x===n?x:null; x=y; }
}
function frac(n,d=1n) {
  if(d<0n) {n=-n;d=-d;}
  const g=gcd(n,d);
  n/=g;d/=g;return d===1n?String(n):String(n)+'/'+String(d);
}
function signedRoot(n,d=1n) {
  const r=sqrt(n);
  return r===null?[]:r===0n?['0']:[frac(-r,d),frac(r,d)];
}
function posDivisors(n) {
  const ds=[];
  for(let i=1;i<=Math.floor(n/i);i++) if(n%i===0) {ds.push(i);if(i*i!==n)ds.push(n/i);}
  return ds.sort((a,b)=>a-b);
}
function support(n) {
  const primes=[];
  for(let p=2;p<=n/p;++p) if(n%p===0) {
    primes.push(p); while(n%p===0)n/=p;
  }
  if(n>1)primes.push(n);
  return primes;
}
function same(a,b){return Array.isArray(a)&&a.length===b.length&&a.every((v,i)=>v===b[i]);}
export function recover(model) {
  if (!same(model.g,[0,50,-15,1]) || !twists.includes(model.d) || !Array.isArray(model.H) || model.H.length!==9 || !model.H.every(Number.isSafeInteger))
    throw Error('The model is outside the v1 Pell family.');
  const h=model.H.map((v,i)=>v-4*G4[i]);
  const b=Math.round(Math.sqrt(Math.sqrt(h[8]))),s=h[7]/(4*b**3);
  const a=(h[6]-6*b*b*s*s)/(4*b**3)+2*b;
  if (!(b>=1 && b<=6 && odd.includes(s) && Number.isInteger(a) && Math.abs(a)<=20 && same(model.H,octic(b,s,a)))) throw Error('The fourth-power identity did not verify.');
  return {b,s,a};
}
function pell(model) {
  const {b,s,a}=recover(model), j=a-2*b;
  const R=Math.abs(a*a-2*s*s), d=model.d;
  const normLevels=posDivisors(R).flatMap(v=>[-v,v]).sort((x,y)=>x-y);
  const discr=s*s-4*b*j, root=sqrt(BigInt(discr));
  const points=[], fibres=[];
  for(const delta of root===null?[]:[...new Set([-root,root])]) {
    let n=-BigInt(s)+delta,q=BigInt(2*b);
    const h=gcd(n,q);n/=h;q/=h;
    const x=frac(n,q), norm=n*n-2n*q*q;
    const y=2n*norm*norm;
    const z=signedRoot(BigInt(d)*n*(n-5n*q)*(n-10n*q)*q,BigInt(Math.abs(d))*q*q);
    fibres.push({x,norm:Number(norm),lifts:2*z.length});
    for(const yi of [frac(-y,q**4n),frac(y,q**4n)]) for(const zi of z) points.push([x,yi,zi]);
  }
  return {status:'complete',field:'Q',genus:9,parameters:{b,s,a},normMultiple:R,normLevels,
    numeratorPrimes:support(10*Math.abs(d)),denominatorPrimes:support(Math.abs(d)),
    denominatorDivides:b,discriminant:discr,fibres,affinePoints:points,infinity:0};
}
const heightLimit=12;
function blind(model) {
  const f=model.f;
  if(!Array.isArray(f)||![6,8,10,12].includes(f.length)||f.at(-1)!==1||
     !f.slice(0,-1).every(x=>Number.isInteger(x)&&Math.abs(x)<=8)||!squarefree(f)) throw Error('Expected a smooth monic odd-degree v1 model.');
  const degree=f.length-1,genus=(degree-1)/2,points=[],coeff=f.map(BigInt);
  for(let q=1;q<=heightLimit;q++) for(let n=-heightLimit;n<=heightLimit;n++) {
    const N=BigInt(n),D=BigInt(q);
    if(gcd(N,D)!==1n)continue;
    let h=1n,p=1n;
    for(let i=degree-1;i>=0;i--) {p*=D;h=h*N+coeff[i]*p;}
    for(const y of signedRoot(h*D,D**BigInt(genus+1))) points.push([frac(N,D),y]);
  }
  return {status:'bounded',field:'Q',genus,heightLimit,affinePoints:points,infinity:1};
}
export function solve(model) {
  if(!model||model.field!=='Q')throw Error('Expected a curve over Q.');
  if(model.family==='pell')return pell(model);
  if(model.family==='blind')return blind(model);
  throw Error('Unknown family.');
}
