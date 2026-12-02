// Exact arithmetic in Z[v]/(field), using a monic irreducible field polynomial.
function ring(field){
  const m=field.length-1,F=field.map(BigInt);
  function trim(a){while(a.length&&a.at(-1)===0n)a.pop();return a;}
  function add(a,b){return trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n)));}
  function scale(a,n){return trim(a.map(c=>c*n));}
  function mul(a,b){
    if(!a.length||!b.length)return [];
    const v=Array(a.length+b.length-1).fill(0n);
    a.forEach((x,i)=>b.forEach((y,j)=>{v[i+j]+=x*y;}));
    for(let i=v.length-1;i>=m;i--){const lead=v.pop();for(let j=0;j<m;j++)v[i-m+j]-=lead*F[j];}
    return trim(v);
  }
  function integer(a){return a?[BigInt(a)]:[];}
  return {int:integer,zero:[],one:[1n],add,mul,scale,neg:a=>scale(a,-1n),sq:a=>mul(a,a)};
}
function evaluate(c,f,x){let v=c.zero;for(let i=f.length-1;i>=0;i--)v=c.add(c.mul(x,v),c.int(f[i]));return v;}
function eliminant(c,coeff,r,k,z){
  // Reduce f(r+Z) to (aZ+b)/d by Z²=(T/z)Z-k, clearing denominators.
  const T=c.add(c.sq(z),c.int(k)),rD=c.scale(z,BigInt(r)),K=BigInt(k);
  let a=c.zero,b=c.zero,d=c.one;
  for(let i=coeff.length-1;i>=0;i--){
    const nextD=c.mul(d,z);
    const nextA=c.add(c.mul(c.add(rD,T),a),c.mul(z,b));
    b=c.add(c.mul(z,c.add(c.scale(b,BigInt(r)),c.scale(a,-K))),c.scale(nextD,BigInt(coeff[i])));
    a=nextA;d=nextD;
  }
  // z times Norm(aZ+b-dY²), as a quadratic in Y².
  const c2=c.mul(z,c.sq(d));
  const c1=c.neg(c.mul(d,c.add(c.scale(c.mul(z,b),2n),c.mul(T,a))));
  const c0=c.add(c.mul(z,c.add(c.sq(b),c.scale(c.sq(a),K))),c.mul(T,c.mul(a,b)));
  return [c0,c1,c2];
}
function vanishes(c,poly,y2){return !c.add(c.mul(c.add(c.mul(poly[2],y2),poly[1]),y2),poly[0]).length;}
export function overlay(job,{radius=2,pole,firstK}={}){
  const c=ring(job.field),f=job.model.f,n=f.length-1;
  if(!Array.isArray(f)||!f.every(Number.isSafeInteger))throw Error('Browser overlay requires integral hyperelliptic coefficients.');
  const r=pole??job.pencils[0][0],k0=firstK??job.pencils[0][1];
  if(!Number.isInteger(k0)||k0<1)throw Error('Use a positive first mirror parameter.');
  const ks=Array.from({length:n+1},(_,i)=>k0+i);
  const active=Math.min(2,job.field.length-1);
  let tuples=[[]];for(let j=0;j<active;j++)tuples=tuples.flatMap(a=>Array.from({length:2*radius+1},(_,i)=>[...a,i-radius]));
  const values=tuples.map(a=>a.map(BigInt)),ys=values.map(y=>c.sq(y)),retained=ks.map(()=>0);
  let direct=0;const accepted=[];
  for(let i=0;i<values.length;i++){
    const x=values[i],z=c.add(x,c.int(-r)),fx=evaluate(c,f,x);
    const polys=z.length?ks.map(k=>eliminant(c,f,r,k,z)):null;
    for(let j=0;j<ys.length;j++){
      const actual=!c.add(fx,c.neg(ys[j])).length;
      let survives=true;
      for(let l=0;l<ks.length;l++){
        survives=survives&&(polys?vanishes(c,polys[l],ys[j]):actual);
        if(survives)retained[l]++;
      }
      if(actual){direct++;accepted.push([tuples[i],tuples[j]]);}
      if(survives!==actual)throw Error('Parallel eliminants and source substitution disagree.');
    }
  }
  return {pole:r,ks,degree:n,radius,activeBasisTerms:active,tested:values.length**2,retained,direct,points:accepted};
}
export function sharpExample(){
  // The false input x=1,y=0 has mirror roots 2,3,4,5,6.
  const c=ring([0,1]),f=[-720,1044,-580,155,-20,1],x=c.one,y=c.zero;
  if(evaluate(c,f,x).length===0)throw Error('The control must be a false point.');
  return [2,3,4,5,6,7].map(k=>vanishes(c,eliminant(c,f,0,k,x),y));
}
