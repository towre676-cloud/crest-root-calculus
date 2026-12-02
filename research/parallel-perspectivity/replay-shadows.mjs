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
const full=JSON.parse(readFileSync(new URL('./full-menu/index.json',import.meta.url)));
const fieldMenu=JSON.parse(readFileSync(new URL('./full-menu/summary.json',import.meta.url)));
assert.equal(full.length,1248);
assert.equal(new Set(full.map(r=>JSON.stringify([r.field,r.f]))).size,1248);
let reductions=0,coordinates=0;
for(const row of full){
  const menu=fieldMenu.find(v=>JSON.stringify(v.field)===JSON.stringify(row.field));
  const j=job(row.seed,row.fieldSeed,'superimposed',menu.fieldMode);
  assert.deepEqual([j.field,j.model.f],[row.field,row.f]);
  coordinates+=overlay(j).tested;
  const pp=places(j).slice(0,3);assert.equal(pp.length,3);
  for(const place of pp){shadow(j,place.p);reductions++;}
}
console.log(full.length+' full-menu pairs, '+coordinates+' coordinate-pair checks, '+reductions+' modular replays.');
