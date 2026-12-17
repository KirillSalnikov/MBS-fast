const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const vm=require('node:vm');
const context={fmt:(x,d)=>String(+x.toFixed(d))};
vm.runInNewContext(fs.readFileSync(require.resolve('../static/accuracy.js'),'utf8'),context);
const {queueAccuracy,estimatePoint,errorPercent}=context;
test('unbounded ratio leaves the configured tolerance visible',()=>{
 const row={error:1e100,target_percent:6,state:'running'};
 const cell=queueAccuracy(row);
 assert.match(cell,/Ошибка пока не определена/);
 assert.match(cell,/Допуск 6%/);
 assert.doesNotMatch(cell,/000000/);
 assert.equal(estimatePoint(row.error,true),null);
 assert.equal(estimatePoint(null,true),null);
 assert.equal(estimatePoint(.025,true),2.5);
 assert.equal(row.error,1e100);
});
test('alternate acceptance and real errors over 100 percent',()=>{
 const cell=queueAccuracy({error:1e100,target_percent:6,launch_target_percent:4,
   acceptance:{state:'evaluated',bound:1e100,interpolation:1e100,round:5}});
 assert.match(cell,/Допуск 6%/);
 assert.doesNotMatch(cell,/000000/);
 assert.equal(errorPercent(1.3),'130%');
 assert.equal(errorPercent(0),'0%');
 assert.equal(errorPercent(null),'—');
});
test('round comparison hides invalid bounds and skips their deltas',()=>{
 context.esc=String;
 vm.runInNewContext(fs.readFileSync(require.resolve('../static/assembly.js'),'utf8'),context);
 assert.match(context.assemblyMetric('Ошибка',1e102,2,'%'),/Нет оценки/);
 const after=context.assemblyMetric('Ошибка',2,1e102,'%');
 assert.match(after,/2%/);assert.doesNotMatch(after,/e\+|00000/);
});
