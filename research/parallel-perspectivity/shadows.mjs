// Degree-one reduction of a seeded Q-model, followed by three independent fibre eliminations.
const primes=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
function mod(a,p){return ((a%p)+p)%p;}
function val(f,x,p){let a=0;for(let i=f.length-1;i>=0;i--)a=mod(a*x+mod(f[i],p),p);return a;}
function inv(a,p){let x=1;for(let j=0;j<p-2;j++)x=mod(x*a,p);return x;}
function trim(a){while(a.length&&a.at(-1)===0)a.pop();return a;}
function squarefree(f,p){
  let a=trim(f.map(c=>mod(c,p))), b=trim(a.slice(1).map((c,i)=>mod((i+1)*c,p)));
  if(a.length!==f.length)return false;
  while(b.length){
    while(a.length>=b.length){
      const d=a.length-b.length,k=mod(a.at(-1)*inv(b.at(-1),p),p);
      b.forEach((c,i)=>{a[d+i]=mod(a[d+i]-k*c,p);});trim(a);
    }
    [a,b]=[b,a];
  }
  return a.length===1;
}
export function places(job){
  const derivative=job.field.slice(1).map((v,i)=>v*(i+1));
  return primes.flatMap(p=>{
    if(!squarefree(job.model.f,p)||job.pencils.some(([,k])=>mod(k,p)===0))return [];
    for(let v=0;v<p;v++)if(val(job.field,v,p)===0&&val(derivative,v,p)!==0)return [{p,v}];
    return [];
  });
}
export function shadow(job,p){
  const f=job.model.f,F=Array.from({length:p},(_,i)=>i);
  const direct=new Set();
  for(const x of F)for(const y of F)if(mod(y*y-val(f,x,p),p)===0)direct.add(x+','+y);
  const poles=[...new Set([...direct].map(pt=>Number(pt.split(',')[0]))),p]; // p denotes infinity
  const layers=job.pencils.map(([r0,k0])=>{
    const r=mod(r0,p),k=mod(k0,p),found=new Set();
    if(!k)throw Error('A pencil degenerates at this prime.');
    for(const y of F)if(mod(y*y-val(f,r,p),p)===0)found.add(r+','+y);
    for(const t of F){
      let a=0,b=0;
      for(let i=f.length-1;i>=0;i--)[a,b]=[mod((r+t)*a+b,p),mod(r*b-k*a+mod(f[i],p),p)];
      for(const y of F){
        const c=mod(b-y*y,p);
        if(mod(c*c+t*a*c+k*a*a,p))continue;
        const zs=a?[mod(-c*inv(a,p),p)]:(c?[]:F);
        for(const z of zs)if(mod(z*z-t*z+k,p)===0)found.add(mod(z+r,p)+','+y);
      }
    }
    if(found.size!==direct.size||[...found].some(pt=>!direct.has(pt)))throw Error('The two finite-field computations disagree.');
    const slope=x=>x===p||x===r?p:mod(x-r+k*inv(mod(x-r,p),p),p);
    return {r,k,values:poles.map(slope)};
  });
  return {p,points:direct.size+1,xValues:poles,layers};
}
