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
test('live progress distinguishes calibration, an older matrix and an unresolved interval',()=>{
 Object.assign(context,{esc:String,clock:String,dateTime:String,duration:String});
 const j={state:'running',target_percent:4,live:{phase:'calibrating',updated:50,depth_passed:false,
   reference_failed:true,reference_depth:28,comparison_depth:30,reference_upper95:.1233,budget:.01},n:28};
 assert.match(queueAccuracy(j),/калибровка/);
 assert.match(context.progressPanel(j),/12.33% при допуске на глубину 1%/);
 assert(context.needsEstimate(j));
 j.live={matrix_round:5,round:6,matrix_error:1.2};
 assert.match(queueAccuracy(j),/Матрица раунда 5 · 120%/);
 j.error=1e100;
 j.live.angles={count:42,total:3231,theta:166,peak:1.62};
 const panel=context.progressPanel(j);
 assert.match(panel,/раунд 6/);
 assert.match(panel,/матрице раунда 5/);
 assert.match(panel,/42 из 3231/);
 assert.match(panel,/162% при θ = 166/);
 assert(!context.needsEstimate({state:'running',method:'adda'}));
 assert(!context.needsEstimate({...j,error:1.2}));
});
test('checkpoint labels separate queued, loading and confirmed restore',()=>{
 Object.assign(context,{esc:String,clock:String,dateTime:String,duration:String});
 assert.match(context.checkpointNote({checkpoint_phase:'queued',checkpoint_time:200}),/продолжения с чекпоинта · 200/);
 assert.equal(context.checkpointNote({}),'');
 assert.match(context.checkpointNote({checkpoint_phase:'restored'}),/Продолжен с чекпоинта/);
 const j={state:'running',live:{phase:'checkpoint_restore'}};
 assert.match(context.progressPanel(j),/Загрузка чекпоинта/);
 assert.match(context.queueAccuracy(j),/Ожидание данных/);
});
