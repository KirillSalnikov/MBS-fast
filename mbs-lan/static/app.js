'use strict';
const $=id=>document.getElementById(id);
const esc=x=>String(x??'').replace(/[&<>"']/g,x=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[x]));
const fmt=(x,d=1)=>x!=null&&Number.isFinite(+x)?(+x).toLocaleString('ru-RU',{maximumFractionDigits:d}):'—';
const clock=x=>x?new Date(x*1000).toLocaleTimeString('ru-RU'):'—';
const names={servers:'Состояние серверов',create:'Создание очереди',queue:'Статус очереди',history:'История запусков',matrix:'База данных матриц',pole:'Параметр от размера',report:'Отчёты по расчётам',settings:'Настройки серверов'};
const displayState=r=>['incomplete','converged'].includes(r.state)&&(r.depth_selection_fallback||r.reason?.includes('Точность по глубине отражений не подтверждена'))?'depth_unconfirmed':r.state;
const states={depth_unconfirmed:'Глубина не подтверждена',running:'В работе',queued:'В очереди сервера',waiting:'Ожидает передачи',pending:'Сохранена на сайте',submitted:'Передана серверу',converged:'Сошлась',failed:'Ошибка',incomplete:'Не завершена',stopped:'Остановлена',cancelled:'Снята с очереди',transferred:'Перенесена',unavailable:'Нет связи',invalid:'Ошибка параметров',conflict:'Конфликт',final:'Итог',intermediate:'Промежуточная',pilot:'Пилотная',reference:'Архив GO',archived:'Архивная'};
const shapes={uploaded:'Частица из файла',arb:'Арбитрари 1',arbitrary:'Произвольная',bullet:'Буллит',column:'Столбик',bullet_rosette:'Буллет-розета',droxtal:'Дроксталл'};
let tab,hosts=[],schema,queue=[],catalog=[],shownMatrix,chartSerial=0,page=0,requestId=null,lastBody='',matrixLoaded=false,formInit=false,plotLib;
const option=(value,label)=>'<option value="'+esc(value)+'">'+esc(label)+'</option>';
function notice(msg,err=false){$('notice').textContent=msg;$('notice').className=err?'err':'';$('notice').hidden=!msg}
async function api(path,body){const opts=body===undefined?{}:{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)};const controller=new AbortController();
 const timer=setTimeout(()=>controller.abort(), /^(queue$|fleet|report\/|sync$|schema$|matrices$)/.test(path)?15000:90000);
 try{const r=await fetch('/api/'+path,{...opts,signal:controller.signal});if(!r.ok){const j=await r.json().catch(()=>({}));const e=new Error(typeof j.detail==='string'?j.detail:'Ошибка запроса ('+r.status+')');e.status=r.status;throw e}return await r.json()}catch(e){if(controller.signal.aborted)throw Error('Сайт не ответил вовремя. Повторите обновление.');throw e}finally{clearTimeout(timer)}}
function guarded(f){return async(...args)=>{try{await f(...args)}catch(e){notice(e.message,true)}}}
function meter(name,u,extra=''){const v=u==null?0:Math.min(100,Math.max(0,u));return '<div class="metric"><div><span>'+esc(name)+'</span><b>'+fmt(u)+'%</b></div><div class="bar"><i style="width:'+v+'%"></i></div>'+extra+'</div>'}
function node(d){const good=d.online;let body='';if(d.last_good){const m=d.mem??{},use=m.MemTotal-m.MemAvailable;body=meter('CPU · '+fmt(d.threads,0)+' лог. потоков',d.cpu)+meter('ОЗУ · '+fmt(use/1024)+' / '+fmt(m.MemTotal/1024)+' ГиБ',100*use/m.MemTotal);
const wg=d.gpu_engine;
if(good&&wg&&!(d.gpus||[]).length&&Math.abs(d.last_good-wg.time)<=200){
body+='<div class="gpu">'+meter('Windows · самый загруженный блок GPU',wg.util,'<small>Выделенная видеопамять '+fmt(wg.used/1024,2)+' ГиБ · '+esc(clock(wg.time))+' · '+fmt(wg.valid,0)+' из '+fmt(wg.total,0)+' замеров</small><small>Показана карта с наибольшим расходом видеопамяти. NVIDIA пока не отвечает.</small>')+'</div>';
}else if(d.gpu_error)body+='<p class="chip off">'+esc(d.gpu_error)+'</p>';
body+=(d.gpus||[]).map(g=>{
const power=g.watts==null?'':'<small>Мощность '+fmt(g.watts,0)+(g.limit_watts>0?' / '+fmt(g.limit_watts,0):'')+' Вт</small>';
const memory=g.used==null||g.total==null?'—':fmt(g.used/1024)+' / '+fmt(g.total/1024);
return '<div class="gpu">'+meter('GPU '+g.index+' · '+g.name,g.util,power+'<small>VRAM '+memory+' ГиБ · '+fmt(g.temp,0)+' °C</small>')+'</div>';
}).join('');
const disks=d.disks??[],disk=disks.find(x=>x.path.includes('/campaigns/')||x.path.includes('/mirror/'))||disks[0];
if(disk){body+='<div class="disk"><span>Диск расчётов</span><b>'+fmt(disk.free/2**30)+' ГиБ свободно</b></div><details><summary>Хранилища и сборка</summary>'+disks.map(x=>'<small>'+esc(x.path)+' · '+fmt(x.percent)+'% занято · '+fmt(x.free/2**30)+' / '+fmt(x.total/2**30)+' ГиБ свободно</small>').join('')+(d.btrfs||[]).map(x=>'<small>Btrfs '+esc(x.devices)+' · метаданные '+fmt(100*x.meta_used/x.meta_total)+'% ('+fmt(x.meta_used/2**30)+' / '+fmt(x.meta_total/2**30)+' ГиБ)</small>').join('')+'<small>Сборка сервера по умолчанию · '+esc((d.revision||'').slice(0,12))+'</small></details>'}
} else body='<p class="muted">'+(d.refreshing?'Подключение по SSH…':'Свежие показания получить не удалось.')+'</p>';
const q=d.counts||{};return '<article class="node '+(good?'':'offline')+'"><div class="nodehead"><span class="host">'+esc(d.host)+'</span><span class="chip '+(good?'':'off')+'">'+(good?'На связи':d.last_good?'Нет связи · архив':d.refreshing?'Опрос':'Нет связи')+'</span></div><div class="kicker">'+(d.last_good?'В работе '+(q.running||0)+' · В очереди '+(q.queued||0)+' · '+clock(d.last_good):'')+(d.paused?' · Пауза':'')+'</div>'+body+'</article>'}
async function servers(){hosts=await api('fleet');const live=hosts.filter(x=>x.online);const stats=[['Серверы на связи',live.length+' / '+hosts.length],['Карты на связи',live.reduce((v,d)=>v+d.gpus.length,0)],['Расчёты в работе',live.reduce((v,d)=>v+(d.counts?.running||0),0)],['В очередях серверов',live.reduce((v,d)=>v+(d.counts?.queued||0),0)]];
$('summary').innerHTML=stats.map(([l,v])=>'<div class="stat"><span>'+l+'</span><strong>'+v+'</strong></div>').join('');$('nodes').innerHTML=hosts.map(node).join('');$('sampletime').textContent='Опрос каждые 20 с · '+clock(Math.max(0,...hosts.map(h=>h.checked||0)));if(!formInit&&schema)initForm();else if(formInit&&$('hostpick').querySelectorAll('input:enabled').length===0&&hosts.some(h=>h.online&&h.modes.includes($('method').value)))$('method').onchange();fillHosts()}
function fillHosts(){const prior=$('qhost').value;$('qhost').innerHTML=option('','Все серверы')+hosts.map(x=>option(x.host,x.host)).join('');$('qhost').value=prior}
function descriptor(f,group){const id=group+'-'+f.key;const args=' id="'+esc(id)+'" data-key="'+esc(f.key)+'" data-group="'+group+'"';let input;
if(f.kind==='select'||f.kind==='boolean'){const vals=f.choices||['on','off'];input='<select'+args+'>'+(group==='adv'?option('','По умолчанию'):'')+vals.map(v=>option(v.value??v,v.label??v)).join('')+'</select>'}
else{let attrs='';for(const k of ['min','max'])if(f[k]!=null)attrs+=' '+k+'="'+esc(f[k])+'"';input='<input'+args+' type="number" step="'+esc(f.step??(f.kind==='integer'?'1':'any'))+'"'+attrs+' placeholder="'+esc(f.default??'Авто')+'">'}
return '<div><label for="'+esc(id)+'">'+esc(f.label)+input+'</label><small>'+esc(f.help??'')+'</small></div>'}
function putFields(where,fs,group){$(where).innerHTML=fs.map(f=>descriptor(f,group)).join('');for(const f of fs){const el=$(group+'-'+f.key);if(group!=='adv'&&f.default!=null)el.value=f.default}}
function goAnglesCount(n){
 const ending=new Intl.PluralRules('ru').select(n);
 return fmt(n,0)+' '+(ending==='one'?'угол':ending==='few'?'угла':'углов');
}
function readGoStep(){
 return Number($('goStep').value.trim().replace(',','.'));
}
function initForm(){if(!hosts.length||!schema||formInit)return;formInit=true;
$('shape').innerHTML=schema.shapes.map(s=>option(s.value,s.label)).join('');shapeFields();
const op=new Set(['wavelength_um','ri_real','ri_imag']);
putFields('optics',schema.fields.filter(f=>op.has(f.key)),'opt');const angle=new Set(['theta_min','theta_max']);putFields('angleFields',schema.fields.filter(f=>angle.has(f.key)),'par');const main=new Set(['tolerance_percent','coherence']);
putFields('mainTolerance',schema.fields.filter(f=>main.has(f.key)),'par');
putFields('params',schema.fields.filter(f=>!op.has(f.key)&&!angle.has(f.key)&&!main.has(f.key)&&!['size_um','depth_budget_percent'].includes(f.key)),'par');
const depthKeys=new Set(['fullauto-depth-max','fullauto-depth-percent']);
putFields('depthControls',schema.advanced.filter(f=>depthKeys.has(f.key)).map(f=>({...f,help:f.key==='fullauto-depth-max'?'От 13 до 28. По умолчанию 28.':'До 60% включительно. По умолчанию 25%.'})),'adv');
for(const [key,val] of [['max',28],['percent',25]]){
 const el=$('adv-fullauto-depth-'+key);el.required=true;el.value=val;el.placeholder=val;
}
$('depthControls').insertAdjacentHTML('beforeend',descriptor(schema.fields.find(f=>f.key==='depth_budget_percent'),'par'));
const direct=$('par-depth_budget_percent'),fraction=$('adv-fullauto-depth-percent');
for(const el of [direct,fraction])el.addEventListener('input',()=>el.setCustomValidity(el.value!==''&&Number(el.value)<=0?'Введите значение больше нуля.':''));
direct.required=true;
$('depthSwitch').onclick=()=>{
 const toDirect=direct.disabled, source=toDirect?fraction:direct, target=toDirect?direct:fraction;
 $('depthSwitch').dataset.mode=toDirect?'absolute':'share';
 source.disabled=true;source.closest('div').hidden=true;
 target.disabled=false;target.setCustomValidity('');target.closest('div').hidden=false;
 if(target.dataset.equivalent)target.value=target.dataset.equivalent;
 else if(!target.value)target.value=toDirect?Number($('par-tolerance_percent').value)/4:25;
 $('depthSwitch').textContent=toDirect?'Задать долю общего допуска':'Задать допуск напрямую';
 target.focus();budget();invalidatePlan();
};
putFields('advanced',schema.advanced.filter(f=>!depthKeys.has(f.key)),'adv');
$('preset').innerHTML=option('','Ввести вручную')+(schema.waves||[]).map((w,i)=>({w,i})).sort((a,b)=>a.w.wavelength_um-b.w.wavelength_um).map(({w,i})=>option(i,'Лёд · λ '+fmt(w.wavelength_um,3)+' мкм')).join('');
$('outputPaths').innerHTML=hosts.map(h=>'<label data-path-host="'+esc(h.host)+'">'+esc(h.host)+'<input id="path-'+esc(h.host)+'" aria-label="Папка результатов на '+esc(h.host)+'" value="'+esc(h.default_output_parent)+'" placeholder="'+esc(h.default_output_parent)+'" spellcheck="false"></label>').join('');
function syncPaths(event){
 const previous=new Map();
 if(event)for(const el of document.querySelectorAll('#execution [data-threads-host]:enabled')){
   previous.set(el.dataset.threadsHost,el.value);
 }
 const selected=[...$('hostpick').querySelectorAll('input:checked')].map(box=>box.value);
 for(const row of $('outputPaths').children)row.hidden=!selected.includes(row.dataset.pathHost);
 const mode=$('method').value;
 const box=$('threadBox'),first=$('threads');
 for(const el of document.querySelectorAll('#execution .extraThreads'))el.remove();
 box.hidden=first.disabled=mode==='cuda'||!selected.length;
 if(first.disabled)return;
 const label=mode==='adda'?'MPI-процессов':'Потоков';
 let last=box;
 selected.forEach((name,index)=>{
   const cap=Math.max(1,Number(hosts.find(h=>h.host===name)?.threads)||1);
   const id=index?'threads-'+name:'threads';
   if(index){
     const extra=document.createElement('label');
     extra.className='extraThreads';
     extra.innerHTML='<span></span><input type="number" step="1" min="1" required>';
     last.after(extra);last=extra;
   }
   last.querySelector('span').textContent=label+' · '+name+' (до '+cap+')';
   const field=last.querySelector('input');
   field.id=id;field.dataset.threadsHost=name;field.max=cap;
   field.value=previous.get(name)??Math.max(1,Math.floor(cap/2));
 });
}
const tolerances={go:'3',po:$('par-tolerance_percent').value};
let currentTolerance='po';
function updateGoRange(){
 const go=$('method').value==='go',control=$('goControl').value,manual=go&&control==='manual';
 for(const id of ['goMin','goMax']){
  $(id).disabled=!manual;$(id+'Box').hidden=!manual
 }
 $('goControls').hidden=!go;
 const input=$('goStep');
 input.disabled=!go;
 input.setCustomValidity('');
 if(!go)return;
 const requested=readGoStep(),intervals=Math.round(180/requested);
 const valid=Number.isFinite(requested)&&requested>0&&intervals>=2&&intervals<=999999;
 const divides=valid&&Math.abs(180/requested-intervals)<1e-8;
 if(!divides){
  const msg=valid?'Для равномерной сетки 180° должно делиться на шаг без остатка.':'Укажите положительный шаг для 2–999999 интервалов.';
  input.setCustomValidity(msg);
  $('goStepNote').textContent=msg;
  $('goRangeNote').textContent='';
  return;
 }
 const step=180/intervals;
 $('goStepNote').textContent='0–180° · '+goAnglesCount(intervals+1);
 const low=step*Math.ceil((manual?Number($('goMin').value):3)/step-1e-10);
 const high=step*Math.floor((manual?Number($('goMax').value):175)/step+1e-10);
 $('goRangeNote').textContent=control==='all'?'Проверяются все интервалы и оба полюса.':
   !(high>low)?'Выберите более широкий диапазон.':
   'Контроль от '+fmt(low,3)+'° до '+fmt(high,3)+'° включительно, '+goAnglesCount(1+Math.round((high-low)/step))+'. Полюса исключены из проверки.';
}
for(const id of ['goControl','goStep','goMin','goMax'])$(id).addEventListener('input',updateGoRange);
function refreshMethod(){
 const mode=$('method').value,adda=mode==='adda',po=['cuda','po'].includes(mode);
 tolerances[currentTolerance]=$('par-tolerance_percent').value;
 currentTolerance=mode==='go'?'go':'po';
 $('par-tolerance_percent').value=tolerances[currentTolerance];
 $('par-tolerance_percent').placeholder=currentTolerance==='go'?'3':'4';
 updateGoRange();
 $('threadBox').hidden=mode==='cuda';$('threads').disabled=mode==='cuda';
 $('threadLabel').textContent=adda?'MPI-процессов на задачу':'Потоков на задачу';
 $('executionNote').textContent=mode==='cuda'?'Потоки CUDA назначает штатный диспетчер GPU. Для ручного выбора потоков используйте режим CPU.':adda?'Один поток на MPI-процесс. Число процессов задаётся для каждого выбранного сервера.':mode==='go'?'GO fullauto · 3% по умолчанию. Углы контроля и углы выходной матрицы задаются раздельно.':'Потоки OpenMP задаются для каждой задачи.';
 if(mode!=='cuda')$('executionNote').textContent+=' При выборе сервера подставляется половина доступных потоков. Значение можно изменить.';
 $('addaControls').hidden=!adda;$('dpl').disabled=!adda;$('averaging').disabled=!adda;
 $('jmax').disabled=!adda||$('averaging').value!=='avg';
 $('mbsFields').hidden=adda;$('mbsFlags').hidden=adda;
 $('deleteCheckpoint').disabled=adda;
 if(adda)$('deleteCheckpoint').checked=false;
 for(const id of ['calculationAngles','poAdvanced','budget'])$(id).hidden=!po;
 for(const el of document.querySelectorAll('#mbsFields [data-group],#angleFields [data-group]')){
   if(el===direct||el===fraction){
     el.disabled=adda||(el===direct)!==($('depthSwitch').dataset.mode==='absolute');
   }else el.disabled=adda||(!po&&el.dataset.key!=='tolerance_percent'&&!el.closest('#depthControls'));
   el.closest('div').hidden=el.disabled;
 }
 const list=hosts.filter(h=>(h.modes||[]).includes(mode)),first=list.find(h=>h.online&&h.host.startsWith('node'))||list.find(h=>h.online);
 $('hostpick').innerHTML=list.map(h=>'<label><input type="checkbox" value="'+esc(h.host)+'" '+(!h.online?'disabled':(mode==='cuda'||h===first)?'checked':'')+'>'+esc(h.host)+(h.online?(mode==='cuda'?'':' · '+fmt(h.threads,0)):' · нет связи')+'</label>').join('');
 syncPaths();budget();invalidatePlan();
}
$('method').onchange=refreshMethod;$('averaging').onchange=()=>{$('jmax').disabled=$('averaging').value!=='avg'};
$('hostpick').addEventListener('change',syncPaths);refreshMethod();flags()}
let budgetTimer, budgetSeq=0;
function budget(){if(!schema||!formInit)return;clearTimeout(budgetTimer);const seq=++budgetSeq;budgetTimer=setTimeout(async()=>{
try{const {params:p,backend}=formBody();
if($('method').value==='adda')return;
const limit=$('adv-fullauto-depth-max'),share=$('adv-fullauto-depth-percent').disabled?$('par-depth_budget_percent'):$('adv-fullauto-depth-percent');
if((p.advanced['fullauto-depth-start']||6)>=Number(limit.value))throw Error('Начальная глубина должна быть меньше предела n.');
if(!limit.validity.valid||!share.validity.valid||Number(share.value)<=0||!$('par-tolerance_percent').value)throw Error('Проверьте общий допуск, предел n и долю допуска.');
const b=await api('budgets',{...p,backend});if(seq!==budgetSeq)return;
$('par-depth_budget_percent').dataset.equivalent=+b.depth_percent.toPrecision(14);
$('adv-fullauto-depth-percent').dataset.equivalent=+b.depth_share_percent.toPrecision(14);
$('depthResult').textContent=(b.depth_percent<1e-8?b.depth_percent.toExponential(3):fmt(b.depth_percent,8))+'%';
$('depthDetail').textContent=fmt(b.depth_share_percent,6)+'% от допуска '+fmt(b.effective_percent,8)+'% · поиск n от '+(p.advanced['fullauto-depth-start']||6)+' до '+limit.value+' · итоговая проверка при n + 2.';
for(const [k,v] of Object.entries({angular_budget_percent:b.interpolation_percent,orientation_budget_percent:b.orientation_ceiling_percent,angular_noise_percent:b.angular_noise_percent})){const el=$('par-'+k);if(el)el.placeholder=v==null?'Не применяется':'Авто · '+fmt(v,6)+'%'}
$('budget').textContent='Фактический общий допуск '+fmt(b.effective_percent,6)+'% · интерполяция θ '+fmt(b.interpolation_percent,6)+'% · удвоение ориентаций до '+fmt(b.orientation_ceiling_percent,6)+'% · резерв глубины '+fmt(b.depth_percent,6)+'%.'}
catch(e){if(seq===budgetSeq){$('budget').textContent='';$('depthResult').textContent='—';$('depthDetail').textContent=e.message}}},160)}
function flags(){const q=$('flagfilter').value.trim().toLowerCase();$('flaglist').innerHTML=(schema.flags||[]).filter(x=>(x.flag+' '+x.help+' '+(x.aliases||[]).join(' ')).toLowerCase().includes(q)).map(x=>'<div class="flagrow"><code>'+esc(x.flag)+' '+esc(Array.isArray(x.args)?x.args.join(' '):x.args||'')+'</code><small>'+esc(x.help)+'</small></div>').join('')}
function formBody(){let p={shape:$('shape').value,advanced:{}};for(const el of document.querySelectorAll('[data-group]')){if(el.disabled||el.value==='')continue;(el.dataset.group==='adv'?p.advanced:p)[el.dataset.key]=el.type==='number'?Number(el.value):el.value}
// Older controllers implement the default 25% without an explicit option.
if(p.advanced['fullauto-depth-percent']===25)delete p.advanced['fullauto-depth-percent'];
if(p.shape==='uploaded' && uploadedFile){p.particle_id=uploadedFile.id;p.particle_name=uploadedFile.name}
const selected=[...$('hostpick').querySelectorAll(':checked')].map(x=>x.value);
const mode=$('method').value;
if(mode!=='adda'&&$('deleteCheckpoint').checked)p.delete_checkpoint=true;
const go=mode==='go'?{go_control:$('goControl').value,go_step:readGoStep(),go_min:Number($('goMin').value),go_max:Number($('goMax').value)}:{};
return {...go,method:mode==='cuda'?'po':mode,backend:mode==='cuda'?'cuda':'cpu',threads_by_host:Object.fromEntries([...document.querySelectorAll('#execution [data-threads-host]:enabled')].map(el=>[el.dataset.threadsHost,Number(el.value)])),dpl:Number($('dpl').value),jmax:Number($('jmax').value),average:$('averaging').value==='avg',priority:$('priority').value,output_parents:Object.fromEntries(selected.map(h=>[h,$('path-'+h).value.trim()||$('path-'+h).placeholder])),name:$('batchname').value.trim(),params:p,hosts:selected,...dimensionBody()}}
let planRows=[], approvedPlan=null, planVersion=0, submitting=false;
function updatePlanActions(){
 $('submitQueue').disabled=!isAdmin||!approvedPlan||submitting;
}
function invalidatePlan(){
 planVersion++;approvedPlan=null;planRows=[];$('plan').hidden=true;updatePlanActions();
}
async function previewPlan(){
 const version=++planVersion, body=plannedBody();
 const prior=approvedPlan;
 if(prior?.request_id===body.request_id)body.commands={...prior.commands};
 approvedPlan=null;updatePlanActions();
 $('planStatus').textContent='Проверяем параметры и распределение по серверам…';
 let rows;
 try{rows=await api('preview',body)}
 catch(error){
  if(version!==planVersion)return null;
  if(body.commands){approvedPlan=prior;updatePlanActions()}
  $('planStatus').textContent=error.message+' Повторите проверку параметров.';
  throw error;
 }
 if(version!==planVersion||JSON.stringify(formBody())!==lastBody)return null;
 approvedPlan={...body,commands:body.commands||{},preview_hosts:rows.map(r=>r.host)};
 showPlan(rows);return approvedPlan;
}
function showPlan(rows){
 planRows=rows;$('plan').hidden=false;
 $('planTitle').textContent='План запуска · '+rows.length;
 $('planStatus').textContent=!rows.length?'План пуст. Укажите размеры для расчёта.':
  approvedPlan?'Проверьте состав плана перед созданием очереди.':'Проверяем распределение по серверам…';
 if(approvedPlan&&rows.some(r=>r.params.delete_checkpoint)){
  $('planStatus').textContent+=' После сходимости чекпоинты этих задач будут удалены. Итоговые файлы сохранятся.';
 }
 $('planItems').innerHTML=rows.map(r=>{
  const size=esc(r.geometry_label);
  const spec=r.params._direct;
  const control=spec?.go_intervals?'<small>Матрица · '+goAnglesCount(spec.go_intervals+1)+'. Контроль · '+(spec.go_control?spec.go_control.map(v=>fmt(v,4)+'°').join('–'):'все углы и полюса')+'</small>':'';
  const pip=spec?.pip?'<small>Подготовка диполей</small><pre>'+esc(spec.pip.join(' '))+'</pre>'+ (spec.argv.includes('avg')?'<details><summary>avg_params.dat</summary><pre>'+esc(spec.avg)+'</pre></details>':''):'';
  const details=approvedPlan?'<details><summary>'+esc(r.host)+' · '+size+' · θ '+fmt(r.params.theta_min??0,4)+'–'+fmt(r.params.theta_max??180,4)+'° · '+(r.priority==='front'?'В начало':'В конец')+'</summary><small>'+esc(r.output)+'</small>'+control+pip+'<label>Команда расчёта<textarea class="commandText" data-command="'+esc(r.id)+'" spellcheck="false" rows="7">'+esc(r.command)+'</textarea></label></details>':'<span>'+size+'</span>';
  return '<div class="planRow">'+details+'<button type="button" class="secondary" data-remove-size="'+esc(r.id)+'" aria-label="Удалить из плана '+size+'">Удалить из плана</button></div>';
 }).join('');
 updatePlanActions();
}
$('plan').addEventListener('click',guarded(async event=>{
 const button=event.target.closest('[data-remove-size]');if(!button||submitting)return;
 const rows=planRows.filter(r=>r.id!==button.dataset.removeSize);
 rewriteShapeRows(rows);
 invalidatePlan();showPlan(rows);
 if(rows.length)await previewPlan();
}));

function plannedBody(){const body=formBody();const ser=JSON.stringify(body);if(lastBody!==ser||!requestId){requestId='xxxxxxxx-xxxx-4xxx-yxxx-xxxxxxxxxxxx'.replace(/[xy]/g,c=>{const v=crypto.getRandomValues(new Uint8Array(1))[0]&15;return(c==='x'?v:(v&3)|8).toString(16)});lastBody=ser;approvedPlan=null}
return {...body,request_id:requestId}}
async function launch(body){
try{const r=await api('submit',body);$('deleteCheckpoint').checked=false;invalidatePlan();lastBody='';$('qsearch').value=r.batch;$('qstate').value='';location.hash='queue';await queues();notice('Очередь сохранена. Состояние передачи видно у каждой задачи.')}catch(e){if(e.status===403){setAdmin(false);openLogin()}throw e}}
function matches(j,q){const normalize=s=>s.toLowerCase().replace(/(\d),(?=\d)/g,'$1.');return normalize([j.id,j.method,j.particle_name,j.host,j.shape,j.size,j.geometry_label,j.wave,j.batch,j.batch_id,j.planned_revision,j.revision,j.transfer_from,j.transfer_to,shapes[j.shape]].join(' ')).includes(normalize(q))}
states.awaiting_checkpoint='Ожидает переноса чекпоинта';
const waitStates=['pending','waiting','submitted','queued','unavailable','awaiting_checkpoint'];
function queueReason(j){
 const m=/^host_memory_admission: available=(\d+) required=(\d+)/.exec(j.reason||'');
 return m?'Ожидает ОЗУ · доступно '+fmt(Number(m[1])/1024,1)+' из требуемых '+fmt(Number(m[2])/1024,1)+' ГиБ':j.reason||''
}
function queueTools(j){
 const position=j.queue_position?'<small>№ '+j.queue_position+' на '+esc(j.host)+'</small>':'';
 if(isAdmin&&j.state==='running'&&j.can_stop){
  if(j.lifecycle_pending)return '<small>Запрошена остановка</small>';
  return '<button class="secondary" type="button" data-stop="'+esc(j.id)+'" data-host="'+esc(j.host)+'" '+(j.online?'':'disabled')+'>Остановить…</button>';
 }
 if(j.pending_edit)return position+'<small>Ожидает подтверждения: '+esc({front:'в начало',back:'в конец',cancel:'снять задачу'}[j.pending_edit])+'</small>';
 if(!isAdmin||!waitStates.includes(j.state)||j.state==='awaiting_checkpoint')return position;
 return position+'<div class="queueActions">'+[['front','В начало'],['back','В конец'],['cancel','Снять из очереди']].map(([action,label])=>'<button class="secondary" data-edit="'+action+'" data-host="'+esc(j.host)+'" data-key="'+esc(j.id)+'" type="button">'+label+'</button>').join('')+'</div>';
}
$('qrows').addEventListener('click',guarded(async event=>{
 const stop=event.target.closest('[data-stop]');
 if(stop){
  const job=queue.find(j=>j.host===stop.dataset.host&&j.id===stop.dataset.stop);
  if(job)await changeRun(job,'stop',stop);return;
 }
 const button=event.target.closest('[data-edit]');if(!button)return;
 const {host,key,edit}=button.dataset;
 if(edit==='cancel'&&!confirm('Снять ожидающий расчёт '+key+' на '+host+'?'))return;
 button.disabled=true;
 try{
  const r=await api('queue/'+encodeURIComponent(host)+'/'+encodeURIComponent(key)+'/edit',{action:edit});
  notice(r.state==='requested'?'Запрос сохранён. Ожидается подтверждение сервера.':r.state==='cancelled'?'Задача снята с очереди.':'Положение в очереди обновлено.');
  await queues();
 }finally{button.disabled=false}
}));
function queueBuild(j){
 const planned=waitStates.includes(j.state);
 const revision=planned?j.planned_revision:j.revision;
 if(!revision)return '<small>'+(planned?'Назначение не подтверждено':'Нет записи')+'</small>';
 const path=planned?j.planned_binary:j.binary_path;
 return '<code title="'+esc(path||revision)+'">'+esc(revision.slice(0,7))+'</code><small>'+(planned?'Назначена':j.state==='running'?'Запущена':'Последний запуск')+'</small>';
}
function queueFolder(j){
 if(!j.output)return '';
 const label=waitStates.includes(j.state)?'Планируемый каталог':'Каталог расчёта';
 const matrix=j.direct&&isAdmin&&['converged','incomplete'].includes(j.state)?'<small><a href="/api/jobs/'+encodeURIComponent(j.host)+'/'+encodeURIComponent(j.id)+'/matrix" download>Скачать матрицу</a></small>':'';
 return matrix+'<button type="button" class="secondary copyPath queueCopy" data-value="'+esc(j.output)+'" title="'+esc(j.output)+'">'+label+' · копировать</button>';
}
function queueTransfer(j){
 const resume=checkpointNote(j);
 if(resume)return resume;
 if(j.transfer_mode==='checkpoint')return '<small>С чекпоинта контроллера</small>';
 if(j.transfer_mode==='verified_jobs')return '<small>С проверенных блоков</small>';
 if(j.transfer_mode==='fresh')return j.refinement_mode==='fresh'?'':'<small>Новый запуск по сохранённым параметрам</small>';
 if(j.transfer_to && j.state==='transferred')return hosts.some(h=>h.host===j.transfer_to)?'<small>Перенесена на '+esc(j.transfer_to)+'</small>':'';
 return j.transfer_from&&hosts.some(h=>h.host===j.transfer_from)?'<small>Перенесена с '+esc(j.transfer_from)+'</small>':'';
}
function queueDepth(j){
 const values=fmt(j.n,0)+' / '+fmt(j.phi,0);
 if(j.depth_selection_fallback)return values+'<small class="warn">Пилот глубины не пройден</small>';
 if(j.automatic_depth==null)return values;
 return values+'<small>'+(j.automatic_depth?'FullAuto':'Фиксированная n')+
   (j.final_checks===false?' · без итоговой проверки':'')+'</small>';
}
function queueStateMatches(j,status){
 if(!status)return true;
 if(status==='active'||status==='waiting')return waitStates.includes(j.state)||(status==='active'&&j.state==='running');
 if(status==='no_estimate')return needsEstimate(j);
 if(status==='pilot_failed')return j.state==='running'&&j.depth_selection_fallback;
 return status===displayState(j);
}
function drawQueue(){const status=$('qstate').value,host=$('qhost').value,q=$('qsearch').value.toLowerCase().trim();
const list=queue.filter(j=>(!host||host===j.host)&&matches(j,q)&&queueStateMatches(j,status)).sort((a,b)=>(b.state==='running')-(a.state==='running')||a.host.localeCompare(b.host)||(a.queue_position??Infinity)-(b.queue_position??Infinity)||(b.priority==='front')-(a.priority==='front')||(a.sequence||0)-(b.sequence||0));const n=40;page=Math.max(0,Math.min(page,Math.ceil(list.length/n)-1));$('qcount').textContent='Задач в списке · '+fmt(list.length,0);$('qrows').innerHTML=list.slice(page*n,(page+1)*n).map(j=>'<tr><td><button '+(j.state==='awaiting_checkpoint'?'type="button" class="jobLink" disabled':'class="jobLink" data-job="'+esc(j.id)+'" data-host="'+esc(j.host)+'"')+'>'+esc(j.particle_name||shapes[j.shape]||j.shape||j.id)+' · '+esc(j.geometry_label||fmt(j.size,3)+' мкм')+'</button><small>λ '+fmt(j.wave,4)+' мкм'+(j.angles?' · θ '+j.angles.map(x=>fmt(x,3)).join('–')+'°':'')+(j.refinement_mode==='fresh'?' · новый запуск по исходным параметрам':j.refinement_mode==='window'?' · из чекпоинта':'')+(j.batch?' · '+esc(j.batch)+' · '+(j.priority==='front'?'В начало':'В конец'):'')+'</small>'+queueFolder(j)+'</td><td>'+esc(j.host)+(j.storage_only?'<small>Хранилище</small>':'')+(j.direct?'<small>'+esc(j.method.toUpperCase())+' · '+fmt(j.threads,0)+(j.method==='adda'?' MPI':' потоков')+'</small>':'')+(j.gpu!=null?' / '+esc(j.gpu):'')+queueTransfer(j)+(j.online===false?'<small>Последний снимок</small>':'')+'</td><td>'+queueBuild(j)+'</td><td><span class="chip '+(j.state==='running'||displayState(j)==='converged'?'':j.state==='failed'||displayState(j)==='depth_unconfirmed'?'warn':'off')+'">'+esc(states[displayState(j)]||j.state)+'</span>'+queueStage(j)+'<small>'+esc(j.edit_detail||queueReason(j))+'</small>'+queueTools(j)+'</td><td>'+queueDuration(j)+'</td><td>'+queueAccuracy(j)+'</td><td>'+fmt(j.round,0)+'</td><td class="orientCount">'+formatLevelCounts(j.counts)+'</td><td>'+queueDepth(j)+'</td></tr>').join('')||'<tr><td colspan="9">По заданным фильтрам задач нет.</td></tr>';$('qpages').innerHTML=list.length>n?'<button class="secondary" id="back">Назад</button><small>'+(page+1)+' / '+Math.ceil(list.length/n)+'</small><button class="secondary" id="next">Далее</button>':'';if($('back')){$('back').disabled=page===0;$('next').disabled=(page+1)*n>=list.length;$('back').onclick=()=>{page--;drawQueue()};$('next').onclick=()=>{page++;drawQueue()}}}
let resumeView=false, stoppedJobs=[];
function setCreateView(resume){
 resumeView=resume&&isAdmin;
 $('form').hidden=resumeView;$('resumePanel').hidden=!resumeView;
 $('createNew').setAttribute('aria-pressed',String(!resumeView));$('createResume').setAttribute('aria-pressed',String(resumeView));
 if(!isAdmin){stoppedJobs=[];$('resumeRows').replaceChildren()}
}
const savedAt=t=>t?new Date(t*1000).toLocaleString('ru-RU'):'Нет чекпоинта';
async function loadStopped(){
 const rows=await api('stopped');if(!isAdmin||!resumeView)return;
 stoppedJobs=rows.sort((a,b)=>(b.finished||0)-(a.finished||0));
 $('resumeCount').textContent=rows.length?'Доступно для продолжения: '+rows.filter(j=>j.online&&j.can_resume&&!j.lifecycle_pending).length+' из '+rows.length:'Остановленных расчётов пока нет.';
 $('resumeRows').innerHTML=rows.map((j,i)=>'<tr><td>'+esc(shapes[j.shape]||j.shape||j.id)+' · '+fmt(j.size,3)+' мкм · λ '+fmt(j.wave,4)+'<small>'+esc(j.id)+'</small></td><td>'+esc(j.host)+'</td><td>'+esc(savedAt(j.checkpoint_time))+'</td><td>'+(j.lifecycle_pending?'Запрос принят':!j.online?'Сервер недоступен':j.can_resume?'<button class="secondary" type="button" data-resume="'+i+'">Продолжить</button>':j.checkpoint_time?'Нет сохранённых параметров запуска':'Восстановление недоступно')+'</td></tr>').join('');
}
async function changeRun(job,action,button){
 const stop=action==='stop', detail=job.checkpoint_time?'Последний чекпоинт: '+savedAt(job.checkpoint_time)+(stop?'. Работа после него может быть потеряна.':'.'):'Чекпоинта нет. После остановки продолжить эту попытку будет невозможно.';
 if(!confirm((stop?'Остановить расчёт':'Вернуть расчёт в очередь')+' '+job.id+' на '+job.host+'?\n'+detail))return;
 button.disabled=true;
 try{
  await api('queue/'+encodeURIComponent(job.host)+'/'+encodeURIComponent(job.id)+'/lifecycle',{action,attempt:job.run_identity,confirmed:true,allow_no_checkpoint:stop&&!job.checkpoint_time});
  notice(stop?'Остановка запрошена. После неё расчёт появится в разделе «Продолжить расчёт».':'Сервер принял запрос на продолжение в исходном каталоге.');
  button.textContent='Запрос принят';
  setTimeout(guarded(async()=>{await api('refresh',{});setTimeout(guarded(()=>resumeView&&tab==='create'?loadStopped():queues()),2200)}),5500);
 }catch(e){button.disabled=false;throw e}
}
$('createNew').onclick=()=>setCreateView(false);
$('createResume').onclick=guarded(async()=>{setCreateView(true);await loadStopped()});
$('resumeRows').addEventListener('click',guarded(async e=>{const b=e.target.closest('[data-resume]');if(b)await changeRun(stoppedJobs[Number(b.dataset.resume)],'resume',b)}));
async function queues(){
 queue=await api('queue');drawQueue();
 const panel=$('jobProgress');
 if(panel){
  const current=queue.find(j=>j.host===panel.dataset.host&&j.id===panel.dataset.job);
  if(current)updateLiveAngles(current,inspectorSeq);
  if(current)panel.innerHTML=current.state==='running'?progressPanel(current):'<p class="hint">Статус изменился. Откройте расчёт повторно для обновления истории.</p>';
 }
}
function displaySize(row){
 if(row.method==='ADDA')return 'ka_eq = '+fmt(row.xeq,5)+' · r_eq = '+fmt(row.size,7)+' мкм';
 if(!row.size_label)return row.size==null?'Размер не указан':fmt(row.size,2)+' мкм';
 if(row.size==null)return row.size_label;
 return row.size_label.replace(/\d+[.,]\d+/g,v=>fmt(Number(v.replace(',','.')),2));
}
function compareOptions(a,b){return typeof a==='number'&&typeof b==='number'?a-b:String(a).localeCompare(String(b),'ru',{numeric:true})}
function fillFilter(id,vals,label,all){const el=$(id),prior=el.value;el.innerHTML=option('',all)+[...new Set(vals.filter(x=>x!=null))].sort(compareOptions).map(v=>option(v,label(v))).join('');if([...el.options].some(x=>x.value===prior))el.value=prior}
async function loadCatalog(){
 const fresh=await api('matrices'), first=!matrixLoaded;
 if(!first && JSON.stringify(fresh.map(r=>({...r,method:r.method||'PO'})))===JSON.stringify(catalog))return;
 catalog=fresh.map(r=>({...r,method:r.method||'PO'}));matrixLoaded=true;
 if(first)await restoreCurves();
 else if(pins.length){
  const available=new Set(catalog.map(r=>r.id));
  pins=pins.filter(p=>available.has(p.id));savePins();renderPins();
 }
 refreshMethodFilters(first);
 const target=first&&catalog.find(r=>r.id===new URLSearchParams(location.search).get('matrix'));
 if(target){
  const key=target.method.toLowerCase();
  if(key==='adda'&&!target.adda_latest)$('addaSeries').value='all';
  for(const k of opticalMethods){$(k+'Enabled').checked=k===key;$(k+'Filters').hidden=k!==key}
  refreshMethod(key,target);
  if(!sizeChecked(key,target.size)){
   const sel=sizeSelection(key);
   if(sel.defaultChecked)sel.exceptions.delete(String(target.size));else sel.exceptions.add(String(target.size));
   refreshSizes(key);
  }
  showAngleControls();
 }
 await filterMatrices(!first,target?.id)}
function modeName(x){return ({geometric:'Геометрическая оптика',coherent:'Когерентный',incoherent:'Некогерентный',orientation_average:'Усреднение по ориентациям'})[x]||x}
const checkedCheckpoints=new Map();
function checkpointGroup(row){
 if(!row.has_checkpoint_link)return row.segment_sources?.length?2:4;
 const check=checkedCheckpoints.get(row.id);
 if(check?.origin!==row.origin)return 1;
 return check.available?0:3;
}
function showCheckpointLabel(){
 const row=catalog.find(item=>item.id===$('msel').value);
 const labels=['Чекпоинт подтверждён на сервере','Ссылка на исходную папку на сервере','Серверные ссылки для отдельных участков','Досчёт недоступен при последней проверке','Ссылка на серверный чекпоинт отсутствует'];
 $('matrixCheckpointLabel').textContent=row&&row.method==='ADDA'?'ADDA/RNF · сертификат и исходная матрица доступны':row&&row.method!=='GO'?labels[checkpointGroup(row)]+(row.has_checkpoint_link?' · '+row.host:
  (row.segment_sources||[]).map(s=>' · '+s.host+' ('+fmt(s.theta_min,3)+'–'+fmt(s.theta_max,3)+'°) '+s.origin).join('')):'';
}
function orderMatrixFiles(list=selectedMethodMatrices()){
 const select=$('msel'), prior=select.value;
 const groups=['Чекпоинт подтверждён','Есть ссылка на серверный чекпоинт','Есть ссылки для отдельных участков','Ссылка есть · досчёт недоступен при проверке','Без ссылки на чекпоинт'];
 const nodes=document.createDocumentFragment();
 const bySize=(a,b)=>(a.size??Infinity)-(b.size??Infinity)||a.wave-b.wave||a.id.localeCompare(b.id);
 function addOptions(parent,rows){
  for(const x of rows.sort(bySize)){
   const label=x.method+' · '+(x.particle_name||x.shape_label||shapes[x.shape]||x.shape)+' · '+displaySize(x)+' · λ '+fmt(x.wave,4)+' · '+x.angles+' · '+(states[x.state]||x.state)+' · '+[x.host,x.source].filter(Boolean).join(' · ');
   parent.append(new Option(label,x.id));
  }
 }
 if($('matrixFileOrder').value==='checkpoint'){
  const buckets=groups.map(()=>[]);
  for(const row of list)buckets[checkpointGroup(row)].push(row);
  buckets.forEach((rows,i)=>{
   if(!rows.length)return;
   const group=document.createElement('optgroup');
   group.label=groups[i]+' ('+rows.length+')';addOptions(group,rows);nodes.append(group);
  });
 }else addOptions(nodes,[...list]);
 select.replaceChildren(nodes);
 if(list.some(row=>row.id===prior))select.value=prior;
 showCheckpointLabel();
}
$('matrixFileOrder').onchange=()=>orderMatrixFiles();
async function filterMatrices(preserve=false,ident){
 const list=selectedMethodMatrices();setCurveChoices(list,preserve===true);
 $('mcount').textContent=list.length+' матриц';orderMatrixFiles(list);if(ident)$('msel').value=ident;await matrix();
}
async function loadPlot(){if(!plotLib)plotLib=new Promise((res,rej)=>{const s=document.createElement('script');s.src='/plotly.js';s.onload=res;s.onerror=()=>{plotLib=null;rej(new Error('Графический модуль недоступен.'))};document.head.append(s)});return plotLib}
async function matrix(){showCheckpointLabel();const seq=++chartSerial;shownMatrix=null;resetRefinement();$('fileCommand').disabled=$('nativeDat').disabled=$('runLog').disabled=true;$('fileFeedback').textContent='';$('matrixFacts').replaceChildren();$('matrixSources').replaceChildren();const r=catalog.find(x=>x.id===$('msel').value);if(!r){$('mmeta').textContent='По заданным фильтрам матриц нет.';await drawMatrix();return}
$('mmeta').textContent=[r.method,r.source,modeName(r.mode),r.normalization,r.angular_note,r.error_percent==null?null:'Ошибка '+fmt(r.error_percent,3)+'%',r.date].filter(Boolean).join(' · ');const m=await api('matrices/'+encodeURIComponent(r.id));if(seq!==chartSerial)return;shownMatrix=m;$('fileCommand').disabled=false;$('refineBox').hidden=m.method!=='PO';$('nativeDat').textContent=m.method==='ADDA'?(m.available_elements.length===16?'Исходная матрица ADDA · Sij':'Исходная точка назад · JSON'):m.method==='GO'?(m.native_file?.endsWith('.dat')?'Скачать исходный DAT':'Скачать исходный CSV'):m.state==='final'?'Одна итоговая матрица · DAT':m.state==='archived'?'Одна архивная матрица · DAT':'Скачать DAT снимка';$('nativeDat').disabled=false;$('runLog').textContent=m.method==='ADDA'?'Сертификат расчёта · JSON':'Скачать лог расчёта';$('runLog').disabled=m.method==='GO';void showMatrixFacts(r,seq);await drawMatrix()}
async function drawMatrix(){await drawComparison()}
async function downloadSource(kind){
 const m=shownMatrix;if(!m)return;
 const button=$(kind==='log'?'runLog':'nativeDat');button.disabled=true;
 const feedback=$('fileFeedback');feedback.textContent=kind==='log'?'Получаю журнал расчёта…':'Получаю файл матрицы…';
 try{
  const r=await fetch('/api/matrices/'+encodeURIComponent(m.id)+'/files/'+kind+'?version='+encodeURIComponent(m.sha256||''));
  if(!r.ok){const e=await r.json();throw Error(e.detail||'Не удалось скачать файл.')}
  const cd=r.headers.get('Content-Disposition')||'';
  const name=cd.match(/filename\*=utf-8''([^;]+)/i)?.[1];
  const filename=name?decodeURIComponent(name):cd.match(/filename="([^"]+)"/)?.[1]||m.id+(kind==='log'?'.log':'.dat');
  const url=URL.createObjectURL(await r.blob());const a=document.createElement('a');a.href=url;a.download=filename;a.click();setTimeout(()=>URL.revokeObjectURL(url),60000);
  if(shownMatrix===m)feedback.textContent=filename.endsWith('_console_tail.txt')?'Скачан сохранившийся конец журнала.':filename;
 }catch(e){if(shownMatrix===m)feedback.textContent=e.message}
 finally{if(shownMatrix===m)button.disabled=false}
}
$('nativeDat').onclick=()=>downloadSource('matrix');$('runLog').onclick=()=>downloadSource('log');
async function switchTab(){const [id,routeHost,routeJob]=location.hash.slice(1).split('/');tab=Object.hasOwn(names,id)&&(id!=='settings'||isAdmin)?id:'servers';Object.keys(names).forEach(k=>$(k).hidden=k!==tab);for(const a of document.querySelectorAll('[data-tab]')){a.classList.toggle('active',a.dataset.tab===tab);if(a.dataset.tab===tab)a.setAttribute('aria-current','page');else a.removeAttribute('aria-current')}$('heading').textContent=names[tab];$('crumb').textContent=({servers:'Серверы',create:'Параметры запуска',queue:'Очередь',history:'История',matrix:'Матрицы',pole:'По размерам',report:'Отчёты',settings:'Настройки'})[tab];notice('');if(tab==='history')await runLogView.load();if(tab==='settings')await openServerSettings();if(tab==='queue'){
 await queues();
 if(routeHost&&routeJob){const id=decodeURIComponent(routeJob);const j=queue.find(x=>x.host===routeHost&&x.id===id);
 if(j)await inspectJob(routeHost,id,(shapes[j.shape]||j.shape)+' · '+fmt(j.size,3)+' мкм');else notice('Эта задача отсутствует в последнем снимке очереди.')}
 }if(tab==='create'&&resumeView&&isAdmin)await loadStopped();if(tab==='pole')await openPole();if(tab==='report')await renderReport();if(tab==='matrix'){if(!matrixLoaded)await loadCatalog();else if(window.Plotly){const visible=$('plot').hidden?[...$('multiPlots').querySelectorAll('.singlePlot')]:[$('plot')];for(const graph of visible)if(graph.data)await Plotly.Plots.resize(graph)}}}
$('refresh').onclick=guarded(async()=>{const b=$('refresh');b.disabled=true;try{if(tab==='history'){await runLogView.load();return}if(tab==='settings'){await openServerSettings(true);return}if(tab==='pole'){await openPole();return}if(tab==='matrix'){const r=await api('matrices/refresh',{});await loadCatalog();notice(r.message||'Каталог обновлён.');if(r.busy)watchSync()}else{await api('refresh',{});if(tab==='report')await renderReport();await servers();if(tab==='queue')await queues();notice('Опрос запущен. Показания обновляются по мере ответа серверов.');setTimeout(guarded(async()=>{await servers();if(tab==='queue')await queues();if(tab==='report')await renderReport()}),1700)}}finally{b.disabled=false}});
$('shape').onchange=()=>shapeFields();$('preset').onchange=()=>{const w=schema.waves[$('preset').value];if(w)for(const [k,v] of Object.entries(w))if($('opt-'+k))$('opt-'+k).value=v};$('optics').oninput=()=>{$('preset').value=''};
$('form').oninput=event=>{
 const id=event.target.dataset.command;
 if(id){
  if(!approvedPlan)return;
  approvedPlan.commands[id]=event.target.value;
  $('planStatus').textContent='Команда изменена. Сервер проверит флаги перед постановкой в очередь.';return
 }
 budget();invalidatePlan()
};$('flagfilter').oninput=flags;
$('preview').onclick=guarded(async()=>{if(!$('form').reportValidity())return;if(await previewPlan())$('plan').scrollIntoView({block:'nearest'})});
$('form').onsubmit=guarded(async e=>{
 e.preventDefault();if(submitting)return;
 if(!isAdmin){openLogin();return}
 if(!approvedPlan||JSON.stringify(formBody())!==lastBody){await previewPlan();return}
 submitting=true;updatePlanActions();
 try{await launch(approvedPlan)}finally{submitting=false;updatePlanActions()}
});
let uploadedFile=null,fileGeneration=0,isAdmin=false;
$('queueLogin').onclick=()=>openLogin();
function setAdmin(value){isAdmin=value;if(tab==='history')runLogView.draw();$('settingsLink').hidden=!value;
 if(!value){clearServerSettings();if(location.hash==='#settings')location.replace('#servers')}
 else if(location.hash==='#settings'&&tab!=='settings'){guarded(switchTab)()}$('createViews').hidden=!value;if(!value)setCreateView(false);$('queueAccess').hidden=value;if(tab==='queue')drawQueue();$('account').textContent=value?'Администратор · Выйти':'Гость · Войти';updatePlanActions();$('particleFile').disabled=!value;$('submitQueue').title=value?'':'Для запуска войдите как администратор'}
function openLogin(){$('loginError').textContent='';$('key').value='';if(!$('auth').open)$('auth').showModal();$('key').focus()}
$('account').onclick=guarded(async()=>{if(isAdmin){await api('logout',{});setAdmin(false)}else openLogin()});
$('cancelLogin').onclick=()=>$('auth').close();
$('loginForm').onsubmit=async e=>{e.preventDefault();try{await api('login',{password:$('key').value});setAdmin(true);$('key').value='';$('auth').close()}catch(err){$('loginError').textContent=err.message}};
async function uploadFile(){
 const file=$('particleFile').files[0];if(!file)return;
 const seq=++fileGeneration;$('fileState').textContent='Проверяем геометрию в MBS-fast…';
 try{const r=await fetch('/api/particles',{method:'POST',headers:{'Content-Type':'application/octet-stream'},body:file});const info=await r.json();
 if(seq!==fileGeneration)return;
 if(!r.ok){if(r.status===403){setAdmin(false);openLogin()}throw Error(info.detail||'Ошибка загрузки файла')}
 uploadedFile={id:info.id,name:file.name};$('fileState').textContent=file.name+' · граней '+info.facets+' · проверено';$('plan').hidden=true;notice('');
 }catch(e){if(seq===fileGeneration)$('fileState').textContent=e.message;throw e}
}
$('particleFile').onchange=guarded(async()=>{fileGeneration++;uploadedFile=null;clearGeometry();const file=$('particleFile').files[0];$('fileState').textContent='';if(!file)return;
 if(file.size>8*1024*1024)throw Error('Максимальный размер файла 8 МиБ.');
 if(isAdmin)await uploadFile();else openLogin()});
for(const k of ['qhost','qstate','qsearch'])$(k).oninput=()=>{page=0;drawQueue()};
$('msel').onchange=guarded(matrix);$('norm').onchange=guarded(drawMatrix);
let matrixScaleOverride=false;
function elementScale(el){return el==='M11'?'log':'linear'}
$('element').onchange=guarded(async()=>{matrixScaleOverride=false;$('scale').value=elementScale($('element').value);await drawMatrix()});
$('scale').onchange=guarded(async()=>{matrixScaleOverride=true;await drawMatrix()});for(let i=1;i<=4;i++)for(let j=1;j<=4;j++)$('element').insertAdjacentHTML('beforeend',option('M'+i+j,'M'+i+j));
window.addEventListener('hashchange',guarded(switchTab));
document.addEventListener('DOMContentLoaded',()=>{
 if(location.hash==='#queue')$('qsearch').value=new URLSearchParams(location.search).get('search')||'';
 guarded(async()=>setAdmin((await api('session')).admin))();guarded(switchTab)();guarded(servers)();guarded(async()=>{schema=await api('schema');initForm()})();
});
let pollPending=false;
setInterval(guarded(async()=>{if(document.hidden||pollPending)return;pollPending=true;try{if(tab==='history'){await runLogView.load();return}if(tab==='create'&&resumeView&&isAdmin)await loadStopped();if(tab==='report')await renderReport();else if(tab==='matrix'){const s=await api('sync');if(s.finished&&s.finished!==lastCatalogSync){lastCatalogSync=s.finished;await loadCatalog()}}else if(tab==='servers'||tab==='queue'){await servers();if(tab==='queue')await queues()}}finally{pollPending=false}}),10000);

let syncTimer,lastCatalogSync;
function watchSync(){clearTimeout(syncTimer);syncTimer=setTimeout(guarded(async()=>{const s=await api('sync');if(s.busy){watchSync();return}if(tab==='matrix'){await loadCatalog();notice('Сбор завершён. Обновлено матриц: '+s.saved+'. Ошибок чтения: '+s.failed+'.')}else matrixLoaded=false}),3500)}
let geometryMesh=null, geomAz=.62,geomEl=.46,geometryVersion=0;
function clearGeometry(){geometryVersion++;geometryMesh=null;$('geomCanvas').hidden=true;$('geomText').textContent='Выберите набор для просмотра.'}
function paintGeometry(){
 const c=$('geomCanvas');if(!geometryMesh||c.hidden)return;const ctx=c.getContext('2d');const w=c.clientWidth,h=c.clientHeight,dpr=Math.min(2,devicePixelRatio||1);c.width=w*dpr;c.height=h*dpr;ctx.scale(dpr,dpr);ctx.clearRect(0,0,w,h);
 const ca=Math.cos(geomAz),sa=Math.sin(geomAz),ce=Math.cos(geomEl),se=Math.sin(geomEl),g=geometryMesh;
 const faces=g.faces.map(poly=>poly.map(p=>{const [x,y,z]=p.map((v,i)=>v-g.mid[i]);const u=x*ca+y*sa,v=-x*sa+y*ca;return [u,z*ce-v*se,v*ce+z*se]})).map(poly=>({p:poly,depth:poly.reduce((s,v)=>s+v[2],0)/poly.length})).sort((a,b)=>a.depth-b.depth);
 const scale=Math.min(w*.43,h*.43)/g.radius;
 for(const f of faces){const p=f.p;if(p.length<3)continue;const a=p[0],b=p[1],d=p[2];const norm=Math.abs((b[0]-a[0])*(d[1]-a[1])-(b[1]-a[1])*(d[0]-a[0]));const cross=[(b[1]-a[1])*(d[2]-a[2])-(b[2]-a[2])*(d[1]-a[1]),(b[2]-a[2])*(d[0]-a[0])-(b[0]-a[0])*(d[2]-a[2]),norm];const shade=norm/(Math.hypot(...cross)||1);ctx.fillStyle='hsl(246,49%,'+(64+shade*17)+'%)';ctx.strokeStyle='#564e87';ctx.lineWidth=.8;ctx.beginPath();p.forEach(([x,y],i)=>ctx[i?'lineTo':'moveTo'](w/2+x*scale,h/2-y*scale));ctx.closePath();ctx.fill();ctx.stroke()}
}
$('geomBtn').onclick=guarded(async()=>{const seq=++geometryVersion;const body=formBody();const row=shapeRows[$('geomRow').value];
if(!row)throw Error('Проверьте параметры частицы.');
$('geomBtn').disabled=true;
try{const m=await api('geometry',{...body.params,...row.dimensions});if(seq!==geometryVersion)return;const pts=m.faces.flat();const mid=[0,1,2].map(i=>(Math.min(...pts.map(p=>p[i]))+Math.max(...pts.map(p=>p[i])))/2);geometryMesh={faces:m.faces,mid,radius:Math.max(...pts.map(p=>Math.hypot(...p.map((v,i)=>v-mid[i]))))||1};geomAz=.62;geomEl=.46;$('geomCanvas').hidden=false;$('geomText').textContent='Граней: '+m.faces.length+' · '+row.geometry_label+' · Dmax по вершинам '+fmt(m.dmax_um,5)+' мкм'+'. Перетащите частицу для вращения.';paintGeometry()}finally{$('geomBtn').disabled=!shapeRows.length}});
for(const id of ['optics','preset'])$(id).addEventListener('input',clearGeometry);
const gc=$('geomCanvas');let drag=null;
gc.onpointerdown=e=>{drag=[e.clientX,e.clientY];gc.setPointerCapture(e.pointerId)};
gc.onpointermove=e=>{if(!drag)return;geomAz+=(e.clientX-drag[0])*.012;geomEl=Math.max(-1.55,Math.min(1.55,geomEl+(e.clientY-drag[1])*.012));drag=[e.clientX,e.clientY];paintGeometry()};
gc.onpointerup=gc.onpointercancel=()=>{drag=null};new ResizeObserver(paintGeometry).observe(gc);
