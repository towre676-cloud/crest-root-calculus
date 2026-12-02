import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {generate,stream,squarefree,solve} from './engine.mjs';
const read=name=>JSON.parse(readFileSync(new URL('./examples/'+name+'.json',import.meta.url)));
const rng=stream(0);
assert.deepEqual(Array.from({length:6},()=>rng.word()),[2462723854,1020716019,454327756,1275600319,1215922603,3678440605]);
assert.throws(()=>generate(-1));assert.throws(()=>generate(2**32));assert.throws(()=>generate(1.5));
assert.equal(squarefree([0,0,1]),false);assert.equal(squarefree([-1,0,1]),true);
assert.equal(generate(115,'blind',2).attempts,2);
for(const [file,mode] of [['seed-4543','pell'],['seed-0','pell'],['blind-4543','blind']]){
  const expected=read(file),draw=generate(expected.seed,mode,3);
  assert.deepEqual({...draw,result:solve(draw.model)},expected);
}
for(const seed of [0,4543]){
  const {model}=generate(seed),exact=solve(model),independent=read('thue-'+seed);
  assert.deepEqual(exact.affinePoints,independent.points);assert.equal(exact.infinity,independent.infinity);
  assert.deepEqual(exact.normLevels,independent.norm_levels);
}
const bad=generate(4543).model;bad.H[0]++;assert.throws(()=>solve(bad));
const edge=2**32-1;
for(const seed of [0,1,edge]) for(let g=2;g<=5;g++){
  const out=solve(generate(seed,'blind',g).model);
  assert.equal(out.genus,g);assert.equal(out.status,'bounded');assert.equal(out.infinity,1);
}
const counts={};let repeated=0;const models=new Set();
for(let seed=0;seed<4096;seed++){
  const {model}=generate(seed),result=solve(model);
  assert.equal(squarefree(model.H),true);
  const key=JSON.stringify(model);
  if(models.has(key))repeated++;else models.add(key);
  for(const f of result.fibres){
    assert.equal(result.normMultiple%Math.abs(f.norm),0);
    assert.equal(result.denominatorDivides%Number(f.x.split('/')[1]??1),0);
  }
  counts[result.affinePoints.length]=(counts[result.affinePoints.length]??0)+1;
}
console.log(JSON.stringify({seedRange:[0,4095],counts,distinctModels:models.size,repeatedModels:repeated,thueReplays:[0,4543]}));
