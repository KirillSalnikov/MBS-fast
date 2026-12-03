'use strict';
let refinementQuery=0,refinementPlan=null,refinementRequest=null;
function resetRefinement(){
 refinementQuery++;refinementPlan=null;refinementRequest=null;
 $('refineBox').open=false;$('refineBox').hidden=true;$('refineControls').hidden=true;
 $('refineRun').hidden=true;$('refineCommand').textContent='';$('refineStatus').textContent='';
}
function recordCheckpointCheck(id,available){
 const row=catalog.find(item=>item.id===id);
 if(!row?.has_checkpoint_link)return;
 checkedCheckpoints.set(id,{available,origin:row.origin});orderMatrixFiles();
}
function formatSource(info){
 return [info.host+' · '+(info.kind==='disk'?'Дисковый чекпоинт':'Снимок памяти'),
  'Исходный допуск '+fmt(info.percent,6)+'%'+(info.error!=null?' · ошибка матрицы '+fmt(info.error,4)+'%':''),
  'Каталог: '+info.root].join('\n');
}
$('refineProbe').onclick=guarded(async()=>{
 const m=shownMatrix;if(!m)return;
 const q=++refinementQuery;refinementPlan=null;$('refineRun').hidden=true;$('refineControls').hidden=true;
 $('refineStatus').textContent='Проверяю чекпоинт на '+(m.host||'сервере')+'…';
 const r=await api('refinements/'+encodeURIComponent(m.id));if(q!==refinementQuery)return;
 recordCheckpointCheck(m.id,r.available);
 $('refineStatus').textContent=r.available?formatSource(r):r.reason;if(!r.available)return;
 $('refineControls').hidden=false;$('refinePercent').value=Number((r.percent/2).toPrecision(6));
 const names={round:'Раунд',target_depth:'Число внутренних отражений',counts_per_seed:'Ориентации на набор по уровням',phi:'Число φ',seeds:'Независимые наборы',evaluated_theta:'Расчётные углы θ',selected_cutoff:'Отсечение'};
 $('refineParams').textContent=Object.entries(r.selected).map(([k,v])=>(names[k]||k)+' · '+JSON.stringify(v)).join('\n');
});
$('refinePercent').oninput=()=>{refinementQuery++;refinementPlan=null;$('refineRun').hidden=true;$('refineCommand').textContent=''};
$('refinePreview').onclick=guarded(async()=>{
 const m=shownMatrix;if(!m)return;const q=++refinementQuery;
 $('refineRun').hidden=true;
 const r=await api('refinements/'+encodeURIComponent(m.id)+'?percent='+encodeURIComponent($('refinePercent').value));
 if(q!==refinementQuery)return;recordCheckpointCheck(m.id,r.available);if(!r.available){$('refineStatus').textContent=r.reason;return}
 refinementPlan=r;refinementRequest=Array.from(crypto.getRandomValues(new Uint8Array(16)),v=>v.toString(16).padStart(2,'0')).join('');
 $('refineCommand').textContent=(r.mode==='window'?'Уточнение из дискового чекпоинта. fullauto проверит и использует сохранённые выборки.':
 'Новый независимый fullauto. Исходные флаги сохранены. Если сборка поддерживает стартовые N и n, они указаны в команде. Ошибка и глубина проверяются заново; старые выборки не переносятся.')+
 '\n'+[r.executable,...r.args].join(' ')+'\n'+(r.mode==='fresh'?'@new_output — отдельная папка задания.':'Результат появится в отдельной папке уточнения.');
 $('refineRun').textContent=r.mode==='window'?'Поставить досчёт в очередь':'Поставить новый расчёт в очередь';$('refineRun').hidden=false;
});
$('refineRun').onclick=guarded(async()=>{
 if(!isAdmin){openLogin();return}
 const r=refinementPlan,m=shownMatrix;if(!r||!m)return;
 $('refineRun').disabled=true;
 try{const result=await api('refinements/'+encodeURIComponent(m.id),{request_id:refinementRequest,percent:r.percent,mode:r.mode,token:r.token,plan_digest:r.plan_digest,priority:$('refinePriority').value});
 $('qsearch').value=result.batch;location.hash='queue';await queues()}finally{$('refineRun').disabled=false}
});

$('refinePriority').onchange=()=>{refinementRequest=Array.from(crypto.getRandomValues(new Uint8Array(16)),v=>v.toString(16).padStart(2,'0')).join('')};
