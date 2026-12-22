'use strict';
const dialog=$('inspect');
let inspectorSeq=0;
const fmtScientific=x=>new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:7}).format(x);
const dateTime=x=>typeof x==='number'&&Number.isFinite(x)?new Date(x*1000).toLocaleString('ru-RU'):String(x??'—');
function duration(seconds){
 if(seconds==null||!Number.isFinite(+seconds)||seconds<0)return '—';
 const v=Math.floor(seconds),h=Math.floor(v/3600),m=Math.floor(v%3600/60);
 return h?h+' ч '+m+' мин':m?m+' мин '+v%60+' с':v+' с';
}
function formatLevelCounts(values){
 if(!Array.isArray(values)||!values.length)return '—';
 return values.map(n=>Number.isSafeInteger(n)&&n>=0?fmt(n,0):'—').join(' / ');
}
function orientationSummary(d){
 const p=d.parameters||{},counts=p.counts_per_seed;
 if(!Array.isArray(counts)||!counts.length){
  if(Number.isSafeInteger(p.orientations))return '<p class="orientationSummary"><b>Ориентации</b> · '+fmt(p.orientations,0)+'</p>';
  return '';
 }
 const depth=Array.isArray(p.depth_levels)&&p.depth_levels.length===counts.length?p.depth_levels:null;
 const seeds=Array.isArray(p.seeds)?p.seeds.length:null;
 const line=counts.map((n,i)=>(i===0?'База':'Поправка '+i)+(depth?' (n = '+fmt(depth[i],0)+')':'')+' · <b>'+fmt(n,0)+'</b>').join('<span aria-hidden="true"> / </span>');
 return '<div class="orientationSummary"><strong>Ориентации на один независимый набор</strong><div>'+line+'</div><small>'+(seeds?'Независимых наборов: '+fmt(seeds,0)+'. ':'')+'При локальном уточнении по θ объём выборки может отличаться по углам.</small></div>';
}
function queueDuration(j){
 if(j.elapsed_seconds==null&&j.started!=null&&j.finished!=null)return duration(j.finished-j.started);
 if(j.elapsed_seconds==null)return waitStates.includes(j.state)?'Ожидает':'—';
 const delta=j.state==='running'&&j.online&&j.seen?Math.max(0,Date.now()/1000-j.seen):0;
 return duration(j.elapsed_seconds+delta);
}
const labels={
 peak_level0_count:'Ориентации базового уровня, максимум на набор',evaluated_theta:'Вычисленные θ', support_theta:'Опорные θ',
 output_statistical95:'Статистическая ошибка выхода', statistical95:'Статистическая ошибка',interpolation_residual95:'Остаток интерполяции',
 change:'Изменение между раундами', pass_streak:'Проверок пройдено подряд',target_depth:'Глубина n',candidate:'Кандидат n',n:'Глубина n',phi:'Число φ',counts_per_seed:'Ориентаций на набор по уровням',depth_levels:'Уровни n',
 round:'Раунд',theta_points:'Углы θ',stage:'Этап',phase:'Фаза',selected_cutoff:'Отсечение',cutoff_estimator:'Оценка отсечения',
 combined_output95:'Ошибка матрицы',combined_error95:'Совместная ошибка',statistical_error95:'Статистическая ошибка',
 interpolation_budget:'Допуск интерполяции',epsilon:'Допуск fullauto',full_angular_coverage:'Полное угловое покрытие',projected_area:'Площадь проекции',
 angular_scattering_integral:'Угловой интеграл рассеяния',Cext:'Cext · экстинкция',Csca:'Csca · рассеяние',Cabs:'Cabs · поглощение',
 Qext:'Qext · экстинкция',Qsca:'Qsca · рассеяние',Qabs:'Qabs · поглощение',g:'g · фактор асимметрии'
};
const fracKeys=new Set(['epsilon','combined_output95','combined_error95','interpolation_budget','statistical_budget','statistical_error95','paired_depth_residual95','Csca_error_estimate_rel','partial_integral_error_estimate_rel','output_statistical95','statistical95','interpolation_residual95','residual_upper95','reference_upper95','max_pointwise95_scaled_M11','max_guard_residual95_scaled_M11']);
function showValue(k,v){
 if(v==null)return '—';
 if(typeof v==='boolean')return v?'да':'нет';
 if(unavailableBound(v))return 'Нет оценки';
 if(typeof v==='number')return fracKeys.has(k)?fmtScientific(v*100)+'%':fmtScientific(v);
 if(Array.isArray(v)&&v.length<=12&&v.every(x=>x===null||typeof x!=='object'))return v.map(x=>showValue(k,x)).join(' / ');
 if(typeof v==='object')return JSON.stringify(v);
 return String(v);
}
function nativeName(k){return labels[k]||k}
function pathRow(title,path){
 return path?'<div class="pathline"><small>'+esc(title)+'</small><code>'+esc(path)+'</code><button type="button" class="secondary copyPath" data-value="'+esc(path)+'">Копировать</button></div>':'';
}
document.addEventListener('click',e=>{const b=e.target.closest('.copyPath');if(!b)return;const value=b.dataset.value;
 function fallback(){
  const t=document.createElement('textarea');t.value=value;t.style.cssText='position:fixed;left:0;top:0;opacity:0';
  (b.closest('dialog')||document.body).append(t);t.select();
  let ok=false;
  try{ok=document.execCommand('copy')}finally{t.remove()}
  b.textContent=ok?'Скопировано':b.closest('.launchStep')?'Выделите команду':'Выделите путь';
 }
 if(navigator.clipboard&&window.isSecureContext)navigator.clipboard.writeText(value).then(()=>b.textContent='Скопировано').catch(fallback);
 else fallback();
});
function paths(d){
 const host=d.host&&d.host!=='see_parameters'?d.host:'';
 const remote=host&&d.origin?.startsWith('/')?pathRow('Исходная матрица на сервере '+host,d.origin):'';
 const directory=host&&d.origin_directory?pathRow('Каталог расчёта на сервере '+host,d.origin_directory):'';
 const segments=(d.segment_sources||[]).map(s=>pathRow('Исходный участок '+s.theta_min+'–'+s.theta_max+'° на сервере '+s.host,s.origin)).join('');
 const local=d.matrix_on_server?'':pathRow('Файл на компьютере портала',d.matrix_path);
 const explanation=local&&!remote&&!segments&&!d.archive_member?'<small>В архиве сохранена локальная матрица. Полный серверный путь к этому файлу в метаданных отсутствует.</small>':'';
 return remote+directory+segments+local+pathRow('Файл внутри исходного архива',d.archive_member)+explanation+(d.group_selector?'<small>Выборка из общего файла · '+esc(showValue('',d.group_selector))+'</small>':'');
}
function integrals(d){
 const a=d.integrals||{},units=d.integral_units||{};
 if(!Object.keys(a).length)return '<p class="muted">В этой публикации интегральные характеристики отсутствуют.</p>';
 const pairs=Object.entries(a).filter(([k,v])=>v!=null&&typeof v==='number');
 const descriptors=Object.entries(a).filter(([k,v])=>v!=null&&typeof v!=='number');
 const standardUnits={Cext:'мкм²',Csca:'мкм²',Cabs:'мкм²',projected_area:'мкм²',angular_scattering_integral:'мкм²'};
 return '<div class="integralgrid">'+pairs.map(([k,v])=>'<div><small>'+esc(nativeName(k))+'</small><strong>'+esc(showValue(k,v))+'</strong> <small>'+esc(fracKeys.has(k)?'':(units[k]==='1'?'безразм.':(units[k]||standardUnits[k]||'')))+'</small></div>').join('')+'</div>'+
 (descriptors.length?'<small>'+descriptors.map(([k,v])=>esc(nativeName(k))+' = '+esc(showValue(k,v))).join(' · ')+'</small>':'')+
 (d.integral_scope?'<p class="muted">'+esc(d.integral_scope)+'</p>':'')+pathRow('Источник интегралов',d.integral_source);
}
function inspectTimes(d){
 const times=[['Время расчёта',duration(d.elapsed_seconds)],['Начат',dateTime(d.started)],['Закончен',dateTime(d.finished)]].filter(x=>x[1]!=='—');
 return times.length?'<div class="timing">'+times.map(([l,v])=>'<span><small>'+l+'</small> <b>'+esc(v)+'</b></span>').join('')+'</div>':'';
}
function valueList(obj){
 return '<dl class="paramsList">'+Object.entries(obj||{}).map(([k,v])=>'<dt>'+esc(nativeName(k))+'</dt><dd>'+esc(showValue(k,v))+'</dd>').join('')+'</dl>';
}
function openInspect(title,subtitle){
 const seq=++inspectorSeq;$('inspectTitle').textContent=title;$('inspectHost').textContent=subtitle||'';$('inspectBody').textContent='Читаю сохранённые этапы контроллера…';
 if(!dialog.open)dialog.showModal();return seq;
}
function eventSeries(events){
 const out=new Map();
 for(const [i,e] of events.entries()){
  for(const [k,v] of Object.entries(e.values||{})){
   let vals;
   if(typeof v==='number')vals=[['',v]];
   else if(Array.isArray(v)&&v.length<=24&&v.every(Number.isFinite))vals=v.map((a,n)=>[' ['+(n+1)+']',a]);
   else continue;
   for(const [suffix,n] of vals){
    const key=k+suffix;if(!out.has(key))out.set(key,{label:nativeName(k)+suffix,key:k,x:[],y:[],text:[]});
    const o=out.get(key);o.x.push(i+1);o.y.push(estimatePoint(n,fracKeys.has(k)));o.text.push(e.step+(e.round!=null?' · раунд '+e.round:''));
   }
  }
 }
 for(const [key,trace] of out)if(!trace.y.some(Number.isFinite))out.delete(key);
 return out;
}
function renderInspector(d,seq){
 if(seq!==inspectorSeq||!dialog.open)return;
 const events=d.events||[],series=eventSeries(events),r=d.round_series||{};
 if(Array.isArray(r.round)){
  for(const [k,vals] of Object.entries(r)){
   if(k==='round'||!Array.isArray(vals)||r.round.length!==vals.length||!vals.some(n=>Number.isFinite(n)&&!unavailableBound(n)))continue;
   series.set('round.'+k,{roundAxis:true,label:nativeName(k)+' · по раундам',key:k,x:r.round,y:vals.map(n=>estimatePoint(n,fracKeys.has(k))),text:r.round.map(n=>'Раунд '+n)});
  }
 }
 const choices=[['Целевая глубина n',['target_depth','physical_target_depth']],['Азимуты φ',['phi','selected_phi','phi_points']],['Опорные θ',['round.support_theta','support_theta','support_rows']],['Базовые ориентации',['round.peak_level0_count','peak_level0_count']]];
 const compact=choices.map(([label,ks])=>{
  const trace=ks.map(k=>series.get(k)).find(x=>x&&x.y.some(Number.isFinite));
  if(!trace)return '';const nums=trace.y.filter(Number.isFinite),first=nums[0],last=nums[nums.length-1],lo=Math.min(...nums),hi=Math.max(...nums);
  return '<div><small>'+label+'</small><strong>'+fmt(first,0)+(lo!==hi?' → '+fmt(last,0):'')+'</strong>'+(lo!==hi?'<small>Диапазон '+fmt(lo,0)+'–'+fmt(hi,0)+'</small>':'')+'</div>';
 }).join('');
 const rows=events.map((e,i)=>'<tr><td>'+esc(i+1)+'</td><td>'+esc(e.step||'Этап')+(e.round!=null?'<small>Раунд '+esc(e.round)+'</small>':'')+'</td><td>'+Object.entries(e.values||{}).map(([k,v])=>'<span class="delta"><b>'+esc(nativeName(k))+'</b> '+esc(showValue(k,v))+'</span>').join(' ')+'</td></tr>').join('');
 const progress=d.progress?'<div id="jobProgress" data-host="'+esc(d.host)+'" data-job="'+esc(d.job)+'">'+progressPanel(d.progress)+'</div>':'';
 const cleanup=d.checkpoint_cleanup==='retired'?'Расчёт сошёлся. Чекпоинт не оставлен, итоговые файлы сохранены.':
   (d.checkpoint_cleanup==='requested'||'--fullauto-delete-checkpoint' in (d.parameters||{}))?
    'Включено удаление чекпоинта после сходимости и записи результатов.':'';
 $('inspectBody').innerHTML=progress+(cleanup?'<p class="hint">'+cleanup+'</p>':'')+(d.progress?'<section id="liveAngles" hidden></section>':'')+inspectTimes(d)+pathRow('Каталог расчёта на '+d.host,d.queue_output)+pathRow(d.planned_binary?'Назначенный бинарник':'Бинарник запуска',d.planned_binary||d.binary_path)+'<section id="assemblyPanel" class="assemblyPanel"></section>'+orientationSummary(d)+(d.coverage?'<p class="hint">'+esc(d.coverage)+'</p>':'')+
 '<h3>Как менялись параметры</h3><div class="integralgrid">'+compact+'</div>'+(d.round_series_coverage?'<small>'+esc(d.round_series_coverage)+'</small>':'')+((events.length||series.size)?(series.size?'<label class="metricSelect">Параметр на графике<select id="historyMetric"></select></label><div id="historyPlot"></div>':'')+
 '<details class="eventtable" '+(events.length<=8?'open':'')+'><summary>Ход подбора · '+events.length+' событий</summary><div class="scrolltable"><table><thead><tr><th>№</th><th>Этап</th><th>Записанные значения</th></tr></thead><tbody>'+rows+'</tbody></table></div></details>':'<p class="muted">Сохранённых этапов подбора нет.</p>')+
 '<details><summary>Заданные и выбранные параметры · '+Object.keys(d.parameters||{}).length+'</summary>'+valueList(d.parameters)+'</details>'+
 '<h3>Интегральные характеристики</h3>'+integrals(d)+paths(d)+
 ((d.log_paths||[]).length?'<details><summary>Источники истории</summary>'+d.log_paths.map(x=>pathRow('Журнал',x)).join('')+'</details>':'');
 if(d.progress)updateLiveAngles(d.progress,seq);
 mountAssembly(d,'assemblyPanel');
 if(!series.size)return;
 const m=$('historyMetric');const keys=[...series.keys()].sort((a,b)=>series.get(b).x.length-series.get(a).x.length);
 m.innerHTML=keys.map(k=>option(k,series.get(k).label+(fracKeys.has(series.get(k).key)?', %':''))).join('');
 const preferred=(series.has('round.output_statistical95')?'round.output_statistical95':null)||keys.find(k=>['combined_error95','combined_output95'].includes(k)&&series.get(k).x.length>1);
 if(preferred)m.value=preferred;
 async function chart(){await loadPlot();if(seq!==inspectorSeq||!dialog.open)return;const o=series.get(m.value);
  await Plotly.react('historyPlot',[{type:'scatter',mode:'lines+markers',x:o.x,y:o.y,text:o.text,line:{color:'#6553bb',width:2},marker:{size:5},hovertemplate:'%{text}<br>%{y:.7g}<extra></extra>'}],
  {margin:{l:70,r:18,t:12,b:55},xaxis:{title:{text:o.roundAxis?'Раунд fullauto':'Порядок сохранённых событий'},gridcolor:'#e7eaf2'},yaxis:{title:{text:fracKeys.has(o.key)?'%':''},gridcolor:'#e7eaf2'},showlegend:false},{responsive:true,displaylogo:false});}
 m.onchange=guarded(chart);guarded(chart)();
}
async function inspectJob(host,id,title){
 const seq=openInspect(title||'Подбор параметров',host+' · '+id);
 try{const d=await api('jobs/'+encodeURIComponent(host)+'/'+encodeURIComponent(id)+'/detail');renderInspector(d,seq)}
 catch(e){if(seq===inspectorSeq)$('inspectBody').textContent=e.message}
}
$('qrows').onclick=e=>{const a=e.target.closest('.jobLink');if(a)void inspectJob(a.dataset.host,a.dataset.job,a.textContent)};
$('inspectClose').onclick=()=>dialog.close();dialog.addEventListener('close',()=>{if(location.hash.startsWith('#queue/'))history.replaceState(null,'','#queue');inspectorSeq++;if(window.Plotly&&$('historyPlot'))Plotly.purge('historyPlot')});
async function showMatrixFacts(r,seq){
 const el=$('matrixFacts');el.textContent='Читаю параметры публикации…';
 try{const d=await api('matrix-detail/'+encodeURIComponent(r.id));if(seq!==chartSerial)return;
 $('matrixSources').innerHTML=paths(d);
 if(r.method==='ADDA'){
  el.innerHTML='<p>'+esc(r.angular_note)+'</p><p>'+esc(r.accuracy_note)+'</p>'+inspectTimes(d)+valueList({
   'ka_eq':r.xeq,'r_eq, мкм':r.size,'λ, мкм':r.wave,'n':r.m_real,'k':r.m_imag,
   'Диполи':r.N,'DPL':r.fixed_dpl,'Критерий':r.precision_policy,
   'Серия':r.series_label,'Срез базы':r.database_snapshot,
   'Элементы':(r.available_elements||[]).join(', '),'Нормировка':r.normalization
  });
  return;
 }
 if(r.method==='GO'){
  el.innerHTML='<small>'+esc((r.available_elements||[]).join(', '))+'</small>';
  return;
 }
 el.innerHTML=orientationSummary(d)+'<details open><summary>Интегральные характеристики</summary>'+inspectTimes(d)+integrals(d)+'</details>'+
 '<div class="detailbuttons"><button type="button" class="secondary" id="matrixHistory">Сборка по раундам</button><button type="button" class="secondary" id="matrixNative" hidden>Ход расчёта на сервере</button></div>';
 $('matrixHistory').onclick=async()=>{const n=openInspect('Сборка матрицы',r.shape_label+' · '+r.angles);try{renderInspector(await api('matrix-history/'+encodeURIComponent(r.id)),n)}catch(e){if(n===inspectorSeq)renderInspector(d,n)}};
 const job=d.job||r.id,host=d.host||r.host;const button=$('matrixNative');
 if(host&&(!queue.length||queue.some(j=>j.id===job&&j.host===host))&&hosts.some(h=>h.host===host)&&seq===chartSerial){
  const records=queue.length?queue:await api('queue');
  if(seq===chartSerial&&records.some(j=>j.id===job&&j.host===host)){button.hidden=false;button.onclick=()=>inspectJob(host,job,'Ход расчёта на сервере')}
 }
 }catch(e){if(seq===chartSerial)el.textContent=e.message}
}
