'use strict';
const runLogView=(()=>{
 const methods={po:'PO · CPU',go:'GO · CPU',adda:'ADDA · MPI',cuda:'PO · CUDA'};
 const files={ready:'Сохранены',pending:'Ожидают сбора',partial:'Частично',none:'Без файлов'};
 const fileLabel=r=>r.archive==='partial'&&r.archive_note.includes('конец большого журнала')&&!r.archive_note.includes('Пропущены')&&!r.archive_note.includes('Нет итоговой')?'Краткий журнал':files[r.archive];
 const bytes=n=>n>=2**30?fmt(n/2**30,2)+' ГиБ':n>=2**20?fmt(n/2**20,1)+' МиБ':fmt(n/1024,0)+' КиБ';
 const selected=new Set(),limit=25;
 let data=[],filtered=[],pageIndex=0,serial=0;
 const name=r=>(r.particle_name||shapes[r.shape]||r.shape||'Частица')+' · '+(r.geometry_label||fmt(r.size,6)+' мкм');
 const title=r=>r.batch||r.id;
 const hasMatrix=r=>r.results?.includes('matrix');
 function links(r,showMatrix=true){
   const url='/api/history/'+r.key+'/';
   const link=(kind,label)=>'<a class="historyGet" href="'+url+kind+'" download>↓ '+label+'</a>';
   const items=[];
   if(hasMatrix(r)){
     if(showMatrix)items.push(link('matrix','Матрица'));
     if(r.results.includes('integrals'))items.push(link('integrals',r.method==='adda'?'Сечения':'Интегралы'));
     items.push(link('results','Итоги ZIP'));
   }
   if(isAdmin)items.push(link('download',r.archive==='none'?'Сводка':'Полный ZIP'));
   return items.length?'<div class="historyLinks">'+items.join('')+'</div>':'';
 }
 function scope(){
   const n=selected.size||filtered.length;
   const batch=selected.size?filtered.filter(r=>selected.has(r.key)):filtered;
   const pending=batch.filter(r=>r.archive==='pending').length;
   const available=batch.filter(hasMatrix).length;
   $('historyMatrixOnly').textContent='С матрицей · '+fmt(data.filter(hasMatrix).length,0);
   const size=batch.reduce((n,r)=>n+(r.archive_bytes||0),0);
   $('historyExports').querySelector('[data-export="zip"]').textContent='Полный ZIP'+(size?' · '+bytes(size):'');
   $('historyScope').textContent=(selected.size?'Выбрано · ':'Все страницы · ')+fmt(n,0)+(pending?' · ожидают архива '+fmt(pending,0):'');
   $('historyAll').checked=!!n&&selected.size===filtered.length;
   $('historyAll').indeterminate=selected.size>0&&selected.size<filtered.length;
   $('historyAll').disabled=!n;
   $('historyLogin').hidden=isAdmin;
   $('historyExports').querySelector('[data-export="zip"]').hidden=!isAdmin;
   for(const b of $('historyExports').querySelectorAll('button'))b.disabled=b.dataset.export==='results'?!available:!n;
 }
 function draw(){
   const q=$('historyQuery').value.trim(),h=$('historyHost').value,m=$('historyMethod').value;
   const st=$('historyState').value,a=$('historyArchive').value;
   filtered=data.filter(r=>($('historyMatrixOnly').getAttribute('aria-pressed')!=='true'||hasMatrix(r))&&(!h||r.host===h)&&(!m||r.method===m)&&(!st||displayState(r)===st)&&(!a||r.archive===a)&&(!q||matches(r,q)));
   const visible=new Set(filtered.map(r=>r.key));
   for(const key of selected)if(!visible.has(key))selected.delete(key);
   const count=filtered.length,pages=Math.ceil(count/limit);
   pageIndex=Math.max(0,Math.min(pages-1,pageIndex));
   $('historyCount').textContent='Найдено '+fmt(count,0)+' из '+fmt(data.length,0)+' · архивов '+fmt(filtered.filter(r=>r.archive==='ready'||r.archive==='partial').length,0);
   $('historyRows').innerHTML=filtered.slice(pageIndex*limit,(pageIndex+1)*limit).map(r=>{
     const at=r.started||r.submitted||r.finished,finished=r.finished&&r.state!=='running';
     const shown=displayState(r);
     const state=shown==='depth_unconfirmed'?'warn':shown==='converged'?'':r.state==='running'||['failed','incomplete'].includes(r.state)?'warn':'off';
     const status=shown==='converged'?'Завершён':states[shown]||shown;
     const matrix=hasMatrix(r)?'<a class="historyGet matrixGet" href="/api/history/'+r.key+'/matrix" download>↓ Матрица</a>':'';
     const label=r.method==='adda'?'MPI':'пот.';
     const worker=[r.gpu!=null?'GPU '+r.gpu:'',r.threads!=null?fmt(r.threads,0)+' '+label:''].filter(Boolean).join(' · ');
     return '<tr data-run="'+r.key+'"><td><input type="checkbox" aria-label="Выбрать '+esc(r.id)+'" '+(selected.has(r.key)?'checked':'')+'></td>'+
       '<td><button class="jobLink" type="button" data-details>'+esc(name(r))+'</button><small>'+esc(dateTime(at))+'</small><small>'+esc(title(r))+'</small>'+matrix+'<button type="button" class="jobLink launchQuick" data-history-command>Команда</button></td>'+
       '<td>'+esc(methods[r.method]||r.method)+'<small>λ '+fmt(r.wave,6)+' мкм</small></td>'+
       '<td>'+esc(r.host)+(r.storage_only&&r.host!=='Архив'?'<small>Хранилище</small>':'')+'<small>'+esc(worker)+'</small></td>'+
       '<td><span class="chip '+state+'">'+esc(status)+'</span>'+(r.error!=null?'<small>Ошибка '+errorPercent(r.error,4,'не определена')+'</small>':'')+'</td>'+
       '<td>'+esc(duration(r.elapsed_seconds))+(finished?'<small>'+esc(dateTime(r.finished))+'</small>':'')+'</td>'+
       '<td><small title="'+esc(r.archive_note)+'">'+esc(fileLabel(r))+'</small>'+(isAdmin&&r.archive_bytes?'<small>'+bytes(r.archive_bytes)+'</small>':'')+links(r,false)+'</td></tr>';
   }).join('')||'<tr><td colspan="7">Нет запусков с такими параметрами.</td></tr>';
   $('historyPages').innerHTML=pages>1?'<button class="secondary" data-move="-1" '+(pageIndex?'':'disabled')+'>Назад</button><span>'+(pageIndex+1)+' / '+pages+'</span><button class="secondary" data-move="1" '+(pageIndex===pages-1?'disabled':'')+'>Далее</button>':'';
   scope();
 }
 async function load(){
   const id=++serial,rows=await api('history');
   if(serial!==id||tab!=='history')return;
   data=rows;
   fillFilter('historyHost',data.map(r=>r.host),v=>v,'Все серверы');
   fillFilter('historyMethod',data.map(r=>r.method),v=>methods[v]||v,'Все методы');
   fillFilter('historyState',data.map(displayState),v=>v==='converged'?'Завершён':states[v]||v,'Все статусы');
   fillFilter('historyArchive',data.map(r=>r.archive),v=>files[v]||v,'Все запуски');
   draw();
 }
 $('historyFilters').oninput=()=>{pageIndex=0;selected.clear();draw()};
 $('historyMatrixOnly').onclick=e=>{
   const pressed=e.currentTarget.getAttribute('aria-pressed')==='true';
   e.currentTarget.setAttribute('aria-pressed',String(!pressed));
   $('historyFilters').oninput();
 };
 $('historyReset').onclick=()=>{
   $('historyMatrixOnly').setAttribute('aria-pressed','false');
   for(const el of $('historyFilters').querySelectorAll('input,select'))el.value='';
   $('historyFilters').oninput();
 };
 $('historyPages').onclick=e=>{if(e.target.dataset.move){pageIndex+=Number(e.target.dataset.move);draw();$('historyCount').scrollIntoView({block:'center'})}};
 $('historyAll').onchange=e=>{selected.clear();if(e.target.checked)for(const r of filtered)selected.add(r.key);draw()};
 $('historyRows').onchange=e=>{
   const key=e.target.closest('tr').dataset.run;
   if(e.target.checked)selected.add(key);else selected.delete(key);
   scope();
 };
 function factsList(values){
   const lines=Object.entries(values).filter(([,v])=>v!=null&&v!=='—').map(([k,v])=>
     '<dt>'+esc(k)+'</dt><dd>'+esc(Array.isArray(v)?v.join(' / '):v)+'</dd>');
   return lines.length?'<dl class="paramsList">'+lines.join('')+'</dl>':'';
 }
 const range=(pair,digits=0)=>pair?.length===2?(pair[0]===pair[1]?fmt(pair[0],digits):pair.map(v=>fmt(v,digits)).join(' – ')):null;
 const percent=v=>v==null?null:errorPercent(v,5);
 const yesNo=v=>v==null?null:v?'Да':'Нет';
 function metrics(items){
   return '<div class="integralgrid runMetrics">'+items.filter(([,v])=>v!=null&&v!=='—').map(([k,v])=>
     '<div><small>'+esc(k)+'</small><strong>'+esc(v)+'</strong></div>').join('')+'</div>';
 }
 function orientations(row,d){
   if(row.method==='adda')return {tile:d.evaluations==null?'':metrics([['Ориентации β, γ',fmt(d.evaluations,0)]]),
     details:'<h3>Диполи и ориентации ADDA</h3>'+factsList({
       'Вычислений частицы (β, γ)':d.evaluations,'Число шагов α':d.alpha_steps,'Усреднение сошлось':yesNo(d.average_converged),
       'Диполей на длину волны (DPL)':d.dpl,'Всего диполей':d.dipoles,'Итераций решателя':d.iterations})};
   const peaks=d.peak_counts??(d.accepted?null:row.counts);
   const levels=d.levels||peaks?.map(x=>[null,x]);
   if(!levels?.length)return {tile:'',details:'<p class="hint">Число ориентаций не сохранено.</p>'};
   const factor=d.seeds||1;
   const stats=levels.map(([lo,hi],i)=>[lo,d.medians_per_seed?.[i],hi].map(x=>x==null?null:x*factor));
   const labels=['Минимум','Медиана','Максимум'];
   const groups=d.orientations||d.orientations_per_seed;
   const selected=groups?.direct||groups?.computed;
   const scope=groups?.direct?'Опорные углы итоговой матрицы':selected?'Все рассчитанные углы':'Только базовый уровень';
   const header=labels.map(k=>'<th>'+k+'</th>').join('');
   const line=(label,values)=>'<tr><th scope="row">'+label+'</th>'+values.map(v=>'<td>'+fmt(v,1)+'</td>').join('')+'</tr>';
   const tile='<div class="orientationTile"><b>Ориентации N на угол</b><small>'+scope+(d.seeds?'':' · на один набор')+'</small>'+
      '<table><thead><tr><th></th>'+header+'</tr></thead><tbody>'+
      (selected?line('Всего',selected.contributions)+(levels.length>1?line('Без повторов',selected.distinct):''):line('База',stats[0]))+
      '</tbody></table></div>';
   const body=stats.map((values,i)=>line(i?'Поправка '+i:'Базовый',values)).join('');
   const all=groups?.computed;
   const details='<h3>Ориентации на угол · все рассчитанные углы'+(all?' ('+fmt(all.angles,0)+')':'')+'</h3>'+
     '<div class="scrolltable"><table class="runLevels"><thead><tr><th>Уровень</th>'+header+'</tr></thead><tbody>'+body+
     (all&&levels.length>1?line('Всего по уровням',all.contributions)+line('Без повторов',all.distinct):'')+'</tbody></table></div>'+
     '<small>'+(d.seeds?'Учтены все независимые наборы ('+fmt(d.seeds,0)+'). ':'Значения на один набор. ')+
     (!all?'Сохранены только максимумы по уровням.':levels.length>1?
       'Для каждого угла сложены база и поправки. Если ориентация встречается на нескольких уровнях, в строке «Без повторов» она учтена один раз. ':'')+
     (groups?.direct?'В таблицу входят и контрольные углы. В верхней плитке учтены только опорные ('+fmt(groups.direct.angles,0)+').':'')+'</small>';
   return {tile,details};
 }
 function renderSummary(row,d){
   const saved=hasMatrix(row),done=displayState(row)==='converged'&&!d.depth_selection_fallback;
   const title=d.accepted?'Принято по порогу оператора':done&&d.total?'Итоговые параметры':row.state==='running'?'Текущие параметры':'Последние сохранённые параметры';
   const target=d.epsilon!=null?percent(d.epsilon):row.target_percent!=null?fmt(row.target_percent,5)+' %':null;
   const phi=range(d.phi)||fmt(d.peak_phi??(d.accepted?null:row.phi),0);
   const n=d.n??(d.accepted?null:row.n);
   let html='<div class="sectionline"><h3>'+title+'</h3>'+
     (saved&&d.total?'<a class="historyGet" href="/api/history/'+row.key+'/final" download="parameters_'+row.key+'.json">↓ Параметры JSON</a>':'')+'</div>';
   const orientation=orientations(row,d);
   html+='<div class="runHeadline">'+orientation.tile+metrics([d.statistical_worst?['Стат. 95 %',percent(d.statistical_worst.error)]:['Ошибка',percent(d.error??row.error)],['Допуск',target],['Глубина n',row.method==='adda'?null:n],
     [d.phi?'Азимуты φ':'Максимум φ',phi],['Время',duration(row.elapsed_seconds)]])+'</div>';
   if(d.depth_selection_fallback||displayState(row)==='depth_unconfirmed'){
     const p=d.depth_pilot;
     html+='<p class="warn"><b>Общий допуск '+(target||'')+' не подтверждён.</b> Подбор глубины не прошёл проверку. Матрица сохранена'+(n!=null?' при n = '+fmt(n,0):'')+'.</p>';
     if(p?.reference_upper95!=null&&p.comparison_depth!=null&&p.reference_depth!=null){
       html+='<p class="hint">Пилот по глубине · верхние оценки 95 % при допуске '+percent(p.budget)+'. '+
         (p.pilot_candidate_depth!=null?'n = '+fmt(p.pilot_candidate_depth,0)+' и '+fmt(p.comparison_depth,0)+' — '+percent(p.residual_upper95)+'. ':'')+
         'Проверка опорной глубины '+fmt(p.reference_depth,0)+' и '+fmt(p.comparison_depth,0)+' — '+percent(p.reference_upper95)+'. '+
         'Эти оценки относятся к пилоту. Итоговая ошибка M11 по ним неизвестна.</p>';
     }
   }
   if(d.statistical_worst)html+='<p class="hint">Максимум статистической оценки 95 % при θ = '+fmt(d.statistical_worst.theta,7)+'°'+
     (d.statistical_budget!=null?' · допуск по ориентациям '+percent(d.statistical_budget):'')+'. Показан максимум по элементам относительно M11 и по отношениям. Ошибка глубины сюда не входит.</p>';
   if(row.method==='go'&&d.total)html+='<p class="hint">Углы GO обозначают центры интервалов. Строго прямое и обратное направления сохранены отдельно в mueller_forward.dat и mueller_backward.dat.</p>';
   if(d.total){
     html+='<h3>Углы θ · '+range(d.theta,7)+'°</h3>'+
       metrics([['Всего углов',fmt(d.total,0)],['Рассчитано, включая контроль',fmt(d.computed,0)],['Без прямого расчёта',fmt(d.without_direct,0)]]);
     if(d.angle_rows)html+='<section class="historyAngles">Загружаю статистику по углам…</section>';
     if(d.direct!=null){
       if(d.controls)html+='<p class="hint">Рассчитано <b>'+fmt(d.computed,0)+'</b> = <b>'+fmt(d.direct,0)+'</b> опорных + <b>'+fmt(d.controls,0)+'</b> контрольных. На контрольных углах решатель проверяет точность интерполяции и записывает в матрицу интерполированные значения.</p>';
       html+='<div class="angleSources"><div aria-hidden="true"><span style="width:'+100*d.direct/d.total+'%"></span></div>'+
         '<span>В матрице напрямую <b>'+fmt(d.direct,0)+'</b></span><span>Интерполировано <b>'+fmt(d.interpolated,0)+'</b>'+
         (d.controls?' = '+fmt(d.without_direct,0)+' + '+fmt(d.controls,0)+' контрольных':'')+'</span></div>';
     }else html+='<p class="hint">В архиве нет полной разметки строк. Точное число интерполированных значений в матрице неизвестно.</p>';
   }else if(!saved&&row.rows!=null)html+=factsList({'Рассчитано углов θ':row.rows});
   if(saved||row.counts)html+=orientation.details;
   const control=d.go_control||row.go_control;
   const extra=factsList({'Раунд':d.round??row.round,'Максимум ошибки в матрице':d.worst?percent(d.worst.error)+' при θ = '+fmt(d.worst.theta,7)+'°':null,
     'Статистическая ошибка 95 % относительно M11':percent(d.max_pointwise95_scaled_M11),
     'Невязка на контрольных углах 95 %':percent(d.max_guard_residual95_scaled_M11),
     'Подбор глубины':d.automatic_depth==null?null:d.automatic_depth?'Автоматический':'Задана вручную',
     'Пилот по глубине 95 %':percent(d.depth_residual),
     'Итоговая проверка глубины':d.depth_check?yesNo(d.depth_check.passed):null,
     'Глубина сравнения':d.depth_check?.comparison_depth,
     'Итоговая невязка по глубине 95 %':percent(d.depth_check?.residual),
     'Интервал проверки GO':control?range(control,6)+'°':null,
     'Углов с оценкой статистической ошибки':fmt(d.checked,0),'Финальные проверки включены':yesNo(d.final_checks),
     'Независимая оценка 95 %':percent(d.independent_combined_error95),
     'Симметрии β / γ':d.symmetry,'Зеркальная симметрия γ':yesNo(d.mirror_gamma),
     'Показатель преломления Re / Im':d.index});
   if(extra)html+='<h3>Сходимость и модель</h3>'+extra;
   const a=d.integrals;
   if(a&&Object.keys(a).length){
     const labels={Cext:'Cext',Csca:'Csca',Cabs:'Cabs',Qext:'Qext',Qsca:'Qsca',Qabs:'Qabs',projected_area:'Площадь проекции',angular_scattering_integral:'Интеграл рассеяния'};
     html+='<h3>Интегральные характеристики</h3>'+(a.full_angular_coverage===0?'<small>Интеграл рассеяния дан только по сохранённому диапазону θ.</small>':'')+
       metrics(Object.entries(labels).map(([k,label])=>[label,a[k]?.toLocaleString('ru-RU',{maximumSignificantDigits:7})]));
   }
   return html;
 }
 $('historyRows').onclick=async e=>{
   const tr=e.target.closest('tr[data-run]');
   if(!tr||e.target.closest('a, input, td:first-child')||(!e.target.closest('[data-details],[data-history-command]')&&window.getSelection()?.toString()))return;
   const row=data.find(r=>r.key===tr.dataset.run);
   if(!row)return;
   if(e.target.closest('[data-history-command]')){
     openInspect('Команда запуска',name(row)+' · λ '+fmt(row.wave,6)+' мкм · '+row.host+' · '+row.id);
     dialog.scrollTop=0;
     $('inspectBody').innerHTML=launchUI.historyBlock(row);
     return;
   }
   const seq=openInspect(name(row),row.host+' · '+row.id);
   dialog.scrollTop=0;
   const facts={'Серия':row.batch,'Метод':methods[row.method],'Состояние':states[displayState(row)],
     'Поставлен':dateTime(row.submitted),'Начало':dateTime(row.started),'Завершение':dateTime(row.finished),
     'Длина волны, мкм':row.wave,'Заданные углы θ, °':row.angles,
     'Потоки или процессы MPI':row.threads,'Видеокарта':row.gpu,'Сборка':row.revision,'Комментарий':row.reason};
   $('inspectBody').innerHTML='<div class="sectionline"><b>'+esc(fileLabel(row))+'</b>'+links(row)+'</div>'+
     '<section id="runSummary">Читаю итоговые параметры…</section>'+
     (row.archive_note?'<p class="hint">'+esc(row.archive_note)+'</p>':'')+
     '<details class="launchDetails"><summary>Команда запуска</summary>'+launchUI.historyBlock(row)+'</details>'+
     '<h3>Запуск</h3>'+factsList(facts)+
     pathRow('Каталог результата',row.output)+
     '<details><summary>Запись запуска в JSON</summary><pre class="historyDetails">'+esc(JSON.stringify(row,null,2))+'</pre></details>';
   let d={},warning='';
   if(hasMatrix(row)){
     try{d=await api('history/'+row.key+'/final')}
     catch(err){warning='<p class="warn">'+esc(err.message)+'</p>'}
   }
   if(seq!==inspectorSeq||!dialog.open)return;
   $('runSummary').innerHTML=warning+renderSummary(row,d);
   const angles=$('runSummary').querySelector('.historyAngles');
   if(angles)void showHistoryAngles(angles,row,d,seq);
 };
 $('historyLogin').onclick=()=>openLogin();
 $('historyExports').onclick=e=>{
   const kind=e.target.dataset.export;
   if(!kind||(!isAdmin&&kind==='zip'))return;
   const form=document.createElement('form');
   form.method='post';form.action='/api/history/export';
   function add(key,value){
     const input=document.createElement('input');input.type='hidden';input.name=key;input.value=value;form.append(input);
   }
   add('format',kind==='csv'&&!isAdmin?'summary':kind);
   for(const row of filtered)if(!selected.size||selected.has(row.key))add('key',row.key);
   document.body.append(form);form.submit();form.remove();
 };
 return {load,draw};
})();
