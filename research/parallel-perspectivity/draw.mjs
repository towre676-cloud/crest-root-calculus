import {generate,stream} from '../curve-generator/engine.mjs';
export const version='parallel-perspectivity-v1';
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a);}
function product(f,v,w){const h=Array(f.length+1).fill(0);f.forEach((c,i)=>{h[i]+=v*c;h[i+1]+=w*c;});return h;}
function symmetric(seed){
  const rng=stream(seed), s=3+rng.pick(16),twist=[-3,-2,-1,1,2,3][rng.pick(6)];
  const orbit=[[s,1],[1-s,1],[1,s],[1,1-s],[s,s-1],[s-1,s]];
  let f=[1];for(const [p,q] of orbit)f=product(f,q,s*q-p);
  while(f.at(-1)===0)f.pop();
  const content=f.reduce(gcd,0)*Math.sign(f.at(-1));
  return f.map(v=>v/content*twist);
}
export function job(seed,fieldSeed,mode='superimposed',fieldMode='quadratic',degree=2,genus=2){
  const fr=stream(fieldSeed),cr=stream(seed);
  let field;
  if(fieldMode==='Q')field=[0,1];
  else if(fieldMode==='quadratic'){const d=[6,-1,2,-3,5,-7,7,13][fr.pick(8)];field=[-d,0,1];}
  else if(fieldMode==='biquadratic'){
    const [a,b]=[[6,-7],[2,3],[5,-7],[2,-3]][fr.pick(4)];
    field=[(a-b)**2,0,-2*(a+b),0,1];
  }else if(fieldMode==='eisenstein'){
    if(!Number.isInteger(degree)||degree<2||degree>12)throw Error('Choose a field degree between 2 and 12.');
    const p=[2,3,5,7][fr.pick(4)];field=[p,...Array.from({length:degree-1},()=>p*(fr.pick(7)-3)),1];
  }else throw Error('Unknown field mode.');
  if(!['superimposed','blind'].includes(mode))throw Error('Unknown curve mode.');
  const f=mode==='superimposed'?symmetric(seed):generate(seed,'blind',genus).model.f;
  // Separate, replayable pencil choices. Distinct poles give distinct involutions.
  const pr=stream((cr.word()^fr.word())>>>0),offset=pr.pick(7)-3;
  const pencils=Array.from({length:3},(_,j)=>[offset+j,1+pr.pick(4)]);
  return {version,seed,fieldSeed,mode,fieldMode,field,model:{f},pencils};
}
