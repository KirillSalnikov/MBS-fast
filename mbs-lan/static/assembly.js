'use strict';

// A round is an observation of the adaptive estimate. Only recorded receipts
// describe the level contributions to a particular published matrix.
function roundFrames(d){
 const series=d.round_series||{},rounds=series.round||[],byRound=new Map();
 rounds.forEach((r,i)=>{
  if(!Number.isInteger(r))return;
  const point={round:r};
  for(const [k,column] of Object.entries(series))if(Array.isArray(column)&&column[i]!=null)point[k]=column[i];
  byRound.set(r,point);
 });
 for(const e of d.events||[]){
  if(e.step!=='Уточнение'||!Number.isInteger(e.round))continue;
  const point=byRound.get(e.round)||{round:e.round};
  for(const [k,v] of Object.entries(e.values||{}))if(point[k]==null)point[k]=v;
  byRound.set(e.round,point);
 }
 return [...byRound.values()].sort((a,b)=>a.round-b.round);
}
function rangeText(a,b){
 if(a==null||b==null)return '—';
 return fmt(a,0)+(a===b?'':'–'+fmt(b,0));
}
function assemblyMetric(name,value,prior,unit='',digits=0){
 if(unavailableBound(value))return '<div><small>'+esc(name)+'</small><b>Нет оценки</b></div>';
 if(!Number.isFinite(value))return '';
 const change=Number.isFinite(prior)&&!unavailableBound(prior)?value-prior:null;
 const delta=change==null?'':change===0?'без изменения':(change>0?'+':'')+fmt(change,digits)+unit;
 return '<div><small>'+esc(name)+'</small><b>'+fmt(value,digits)+esc(unit)+'</b><small>'+esc(delta)+'</small></div>';
}
function roundReceipts(a){
 const all=a.source_ref_count,receipts=a.source_rounds||[],created=a.creation_rounds||[];
 if(!receipts.length&&!created.length&&a.source_origin_unknown_refs==null)return '';
 let html='<div class="receipts"><h4>Какие источники вошли в эту матрицу</h4>';
 if(receipts.length){
  html+='<small>Совпадающие ссылки на расчётные блоки в ведомости раунда и в выбранной матрице. Один блок может встречаться в нескольких раундах.</small>';
  for(const r of receipts){
   const width=all>0?Math.min(100,100*r.matched_refs/all):0;
   html+='<div class="receiptRow"><span>Раунд '+fmt(r.round,0)+'</span><div class="receiptBar"><i style="width:'+width+'%"></i></div><b>'+fmt(r.matched_refs,0)+' / '+fmt(all,0)+'</b></div>';
  }
 }
 if(created.length)html+='<small>Создание источников подтверждено журналом: '+created.map(r=>'раунд '+fmt(r.round,0)+' · '+fmt(r.source_refs,0)+' ссылок').join(' / ')+'.</small>';
 if(a.completion_rounds?.length)html+='<small>Завершение источников подтверждено: '+a.completion_rounds.map(r=>'раунд '+fmt(r.round,0)+' · '+fmt(r.unique_sources,0)+' блоков').join(' / ')+'.</small>';
 if(a.source_origin_unknown_refs>0)html+='<small>Раунд создания не установлен для '+fmt(a.source_origin_unknown_refs,0)+' ссылок.</small>';
 return html+'</div>';
}
function selectedAngles(a){
 const angles=a.angle_samples||[];
 if(!angles.length)return '';
 const rows=angles.map(r=>'<tr><td>'+fmt(r.theta,6)+'°</td><td>'+esc(({direct:'Прямой расчёт',interpolated:'Интерполяция'})[r.value_source]||r.value_source||'—')+'</td><td>'+formatLevelCounts(r.counts_per_seed)+'</td><td>'+fmt(r.phi_points,0)+'</td></tr>').join('');
 return '<details><summary>Примеры по углам · '+angles.length+' из '+fmt(a.angle_table_rows||angles.length,0)+'</summary><div class="scrolltable angleExamples"><table><thead><tr><th>θ</th><th>Значение в файле</th><th>Ориентаций на набор по уровням</th><th>φ</th></tr></thead><tbody>'+rows+'</tbody></table></div>'+pathRow('Полная угловая таблица',a.angle_source_path)+'</details>';
}
function composition(a){
 if(!a)return '';
 const levels=a.levels||[];
 const parts=levels.map((l,i)=>{
  const count=rangeText(l.n_min,l.n_max),kind=i===0?'Базовый уровень':'Поправка '+i;
  const term=(i===0&&l.depth!=null?'M(n='+l.depth+')':l.depth!=null&&l.lower_depth!=null?'M(n='+l.depth+') − M(n='+l.lower_depth+')':'')||l.meaning;
  return '<div class="level"><small>'+esc(kind)+'</small><b>'+esc(term||'Уровень '+(l.level??i))+'</b>'+
   (count==='—'?'':'<span>'+count+' ориент. / набор</span>')+
   (Array.isArray(l.seeds)&&l.seeds.length?'<span>Наборов: '+fmt(l.seeds.length,0)+'</span>':'')+
   (l.plus_refs!=null?'<small>Ссылки в ведомости: +'+fmt(l.plus_refs,0)+(l.minus_refs?' / −'+fmt(l.minus_refs,0):'')+'</small>':'')+'</div>';
 }).join('<i aria-label="плюс">+</i>');
 const grid=[];
 if(a.direct_rows!=null)grid.push('Углов прямого расчёта: '+fmt(a.direct_rows,0));
 if(a.support_rows!=null)grid.push('Опорных углов: '+fmt(a.support_rows,0));
 if(a.interpolated_rows!=null)grid.push('Интерполированных строк полной сетки: '+fmt(a.interpolated_rows,0));
 if(a.matrix_rows!=null)grid.push('Строк в выбранном файле: '+fmt(a.matrix_rows,0));
 const title=({final:'Итоговая матрица',round:'Матрица раунда',pilot:'Пилотный расчёт',ensemble:'Ансамблевое среднее',legacy:'Архивный расчёт',segments:'Сборка угловых участков'})[a.kind]||'Сохранённая матрица';
 let html='<div class="composition"><h4>'+esc(title)+(a.round!=null?' · раунд '+fmt(a.round,0):'')+'</h4>';
 html+=roundReceipts(a);
 if(a.kind==='pilot'&&a.candidate!=null)html+='<p>Проверяемая глубина n = '+fmt(a.candidate,0)+(a.pilot_count_min!=null?' · '+rangeText(a.pilot_count_min,a.pilot_count_max)+' ориент. / набор':'')+'</p>';
 if(a.segments?.length)html+='<div class="sumline">'+a.segments.map(t=>'<div class="level"><small>Угловой участок</small><b>'+fmt(t.theta_min,4)+'–'+fmt(t.theta_max,4)+'°</b><span>'+fmt(t.rows,0)+' строк'+(t.round!=null?' · раунд '+fmt(t.round,0):'')+'</span></div>').join('')+'</div>';
 if(parts)html+='<div class="sumline">'+parts+'</div>';
 if(a.unique_source_count!=null)html+='<p class="assemblySrc">'+fmt(a.unique_source_count,0)+' уникальных источников в ведомости сборки'+(a.source_ref_count!=null?' · ссылок на них: '+fmt(a.source_ref_count,0):'')+'</p>';
 if(grid.length)html+='<div class="gridResult"><b>Угловая матрица</b> · '+grid.map(esc).join(' &nbsp;·&nbsp; ')+'</div>';
 html+=selectedAngles(a);
 if(a.coverage)html+='<small>'+esc(a.coverage)+'</small>';
 if(a.source_examples?.length)html+='<details><summary>Примеры блоков из ведомости</summary><div class="scrolltable"><table><thead><tr><th>Уровень</th><th>Знак</th><th>N</th><th>Seed</th><th>Блок</th></tr></thead><tbody>'+a.source_examples.map(x=>'<tr><td>'+fmt(x.level,0)+'</td><td>'+(x.sign===1?'+':'−')+'</td><td>'+fmt(x.n,0)+'</td><td>'+fmt(x.seed,0)+'</td><td><code>'+esc(x.source)+'</code></td></tr>').join('')+'</tbody></table></div></details>';
 if(a.source_path)html+='<details><summary>Источник состава</summary>'+pathRow('Ведомость',a.source_path)+'</details>';
 return html+'</div>';
}
function drawRoundMap(box,frames,choose){
 const columns=[['peak_level0_count','База N'],['support_theta','Опорные θ'],['evaluated_theta','Прямые θ'],['output_statistical95','Стат. ошибка, %']]
  .filter(([key])=>frames.some(r=>Number.isFinite(r[key])&&!unavailableBound(r[key])));
 if(frames.length<2||!columns.length)return;
 const plot=box.querySelector('.roundMap');
 const x=frames.map(r=>String(r.round)),y=columns.map(k=>k[1]),z=[],raw=[];
 for(const [key] of columns){
  const actual=frames.map(f=>estimatePoint(f[key],key==='output_statistical95'));
  const valid=actual.filter(Number.isFinite),lo=Math.min(...valid),hi=Math.max(...valid);
  raw.push(actual.map(v=>v==null?'—':fmtScientific(v)));
  z.push(actual.map(v=>v==null?null:hi>lo?(v-lo)/(hi-lo):0.4));
 }
 return loadPlot().then(async()=>{
  if(!plot.isConnected)return;
  await Plotly.react(plot,[{type:'heatmap',x,y,z,customdata:raw,zmin:0,zmax:1,xgap:frames.length<=50?1:0,ygap:2,
   colorscale:[[0,'#e6e5f5'],[.55,'#a69cd7'],[1,'#59449e']],showscale:false,hoverongaps:false,
   hovertemplate:'Раунд %{x}<br>%{y}: %{customdata}<extra></extra>'}],
   {height:165,margin:{l:128,r:12,t:7,b:38},xaxis:{type:'category',title:{text:'Сохранённые раунды'},nticks:10,fixedrange:true},yaxis:{autorange:'reversed',fixedrange:true},paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)'},
   {responsive:true,displayModeBar:false});
  if(plot.isConnected)plot.on('plotly_click',e=>{const index=frames.findIndex(f=>String(f.round)===String(e.points[0].x));if(index>=0)choose(index)});
 });
}

function mountAssembly(d,target){
 const frames=roundFrames(d),a=d.assembly,box=$(target);
 if(!box)return;
 box.replaceChildren();
 if(!frames.length&&!a){box.innerHTML='<p class="muted">В этой записи состав матрицы по раундам не сохранён.</p>';return}
 box.innerHTML='<div class="assemblyhead"><h3>Сборка по раундам</h3></div>'+
 (frames.length?(frames.length>1?'<div class="roundMap"></div><small>Нажмите на раунд. Более тёмный цвет показывает большее значение внутри строки.</small>':'')+'<div class="roundNav"><button class="secondary prev" type="button" aria-label="Предыдущий сохранённый раунд">‹</button><label>Раунд <select class="roundSelect"></select></label><button class="secondary next" type="button" aria-label="Следующий сохранённый раунд">›</button></div><div class="frame"></div>':'')+composition(a);
 if(!frames.length)return;
 const select=box.querySelector('.roundSelect'),prev=box.querySelector('.prev'),next=box.querySelector('.next');
 select.innerHTML=frames.map((r,i)=>option(i,r.round)).join('');
 function display(i){
  const f=frames[i],p=i&&frames[i-1].round===f.round-1?frames[i-1]:{};
  select.value=i;prev.disabled=i===0;next.disabled=i===frames.length-1;
  const metrics=assemblyMetric('База · максимум N на набор',f.peak_level0_count,p.peak_level0_count)+
   assemblyMetric('Опорные θ',f.support_theta,p.support_theta)+assemblyMetric('Вычисленные θ',f.evaluated_theta,p.evaluated_theta)+
   assemblyMetric('Ошибка выхода (стат.)',f.output_statistical95==null?null:f.output_statistical95*100,p.output_statistical95==null?null:p.output_statistical95*100,'%',3);
  const parts=Array.isArray(f.counts_per_seed)?'<small>Записанные N на набор по уровням: '+formatLevelCounts(f.counts_per_seed)+'</small>':'';
  box.querySelector('.frame').innerHTML='<div class="roundFlow"><span>'+(f.round===0?'Старт':p.round!=null?'Раунд '+p.round:'Предыдущая запись недоступна')+'</span><i aria-hidden="true"></i><strong>Раунд '+fmt(f.round,0)+'</strong></div><div class="roundMetrics">'+metrics+'</div>'+parts+
   (p.round!=null?'<small>Изменения относительно раунда '+fmt(p.round,0)+'.</small>':'');
 }
 select.onchange=()=>display(+select.value);prev.onclick=()=>display(+select.value-1);next.onclick=()=>display(+select.value+1);
 display(frames.length-1);
 guarded(async()=>{await drawRoundMap(box,frames,display)})();
}
