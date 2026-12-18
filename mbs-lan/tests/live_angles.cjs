const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const vm=require('node:vm');
const context={};
vm.runInNewContext(fs.readFileSync(require.resolve('../static/history-angles.js'),'utf8'),context);

test('round comparison only matches measured common angles',()=>{
 const points=[
  {n:32,previous:[1.4,16,24,true]},
  {n:32,previous:[1.2,16,24,true],unresolved:['M12']},
  {n:16,previous:[1.2,16,24,true],unresolved:['M12']},
  {n:16,previous:[0.8,16,24,false],unresolved:['M12']},
  {n:16,unresolved:['M12']},
  {n:16},
 ];
 const changes=context.roundChanges(points);
 for(const [key,ix] of Object.entries({increased:[0,1],gained:[0],pending:[1],unchanged:[2],lost:[3]})){
  assert.deepEqual(Array.from(changes[key][1]),ix.map(i=>points[i]));
 }
});
