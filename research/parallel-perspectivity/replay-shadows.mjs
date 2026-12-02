import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {job} from './draw.mjs';
import {places,shadow} from './shadows.mjs';
import {overlay,sharpExample} from './overlay.mjs';
assert.deepEqual(sharpExample(),[true,true,true,true,true,false]);
let tested=0;
const rows=JSON.parse(readFileSync(new URL('./receipts/campaign.json',import.meta.url)));
let count=0;
for(const row of rows){
  const j=job(row.seed,row.fieldSeed,row.mode,row.fieldMode,3,row.genus);
  assert.deepEqual([j.model.f,j.field,j.pencils],[row.f,row.field,row.pencils]);
  tested+=overlay(j).tested;
  for(const {p} of places(j).slice(0,3)){shadow(j,p);count++;}
}
console.log(rows.length+' seeded model/field replays and '+count+' prime-field cross-checks and '+tested+' number-field coordinate pairs passed.');
