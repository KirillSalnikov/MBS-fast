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
   filtered=data.filter(r=>($('historyMatrixOnly').getAttribute('aria-pressed')!=='true'||hasMatrix(r))&&(!h||r.host===h)&&(!m||r.method===m)&&(!st||r.state===st)&&(!a||r.archive===a)&&(!q||matches(r,q)));
   const visible=new Set(filtered.map(r=>r.key));
   for(const key of selected)if(!visible.has(key))selected.delete(key);
   const count=filtered.length,pages=Math.ceil(count/limit);
   pageIndex=Math.max(0,Math.min(pages-1,pageIndex));
   $('historyCount').textContent='Найдено '+fmt(count,0)+' из '+fmt(data.length,0)+' · архивов '+fmt(filtered.filter(r=>r.archive==='ready'||r.archive==='partial').length,0);
   $('historyRows').innerHTML=filtered.slice(pageIndex*limit,(pageIndex+1)*limit).map(r=>{
     const at=r.started||r.submitted||r.finished,finished=r.finished&&r.state!=='running';
     const state=r.state==='converged'?'':r.state==='running'||['failed','incomplete'].includes(r.state)?'warn':'off';
     const status=r.state==='converged'?'Завершён':states[r.state]||r.state;
     const matrix=hasMatrix(r)?'<a class="historyGet matrixGet" href="/api/history/'+r.key+'/matrix" download>↓ Матрица</a>':'';
     const label=r.method==='adda'?'MPI':'пот.';
     const worker=[r.gpu!=null?'GPU '+r.gpu:'',r.threads!=null?fmt(r.threads,0)+' '+label:''].filter(Boolean).join(' · ');
     return '<tr data-run="'+r.key+'"><td><input type="checkbox" aria-label="Выбрать '+esc(r.id)+'" '+(selected.has(r.key)?'checked':'')+'></td>'+
       '<td><button class="jobLink" type="button" data-details>'+esc(name(r))+'</button><small>'+esc(dateTime(at))+'</small><small>'+esc(title(r))+'</small>'+matrix+'</td>'+
       '<td>'+esc(methods[r.method]||r.method)+'<small>λ '+fmt(r.wave,6)+' мкм</small></td>'+
       '<td>'+esc(r.host)+'<small>'+esc(worker)+'</small></td>'+
       '<td><span class="chip '+state+'">'+esc(status)+'</span>'+(r.error!=null?'<small>Ошибка '+fmt(100*r.error,4)+'%</small>':'')+'</td>'+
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
   fillFilter('historyState',data.map(r=>r.state),v=>v==='converged'?'Завершён':states[v]||v,'Все статусы');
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
 $('historyRows').onclick=e=>{
   if(!e.target.closest('[data-details]'))return;
   const row=data.find(r=>r.key===e.target.closest('tr').dataset.run);
   openInspect(name(row),row.host+' · '+row.id);
   const facts={'Серия':row.batch,'Метод':methods[row.method],'Состояние':states[row.state],
     'Поставлен':dateTime(row.submitted),'Начало':dateTime(row.started),'Завершение':dateTime(row.finished),
     'Длительность':duration(row.elapsed_seconds),'Длина волны, мкм':row.wave,'Углы θ, °':row.angles,
     'Потоки или процессы MPI':row.threads,'Видеокарта':row.gpu,'Сборка':row.revision,
     'Допуск, %':row.target_percent,'Ошибка, %':row.error!=null?100*row.error:null,
     'Раунд':row.round,'Ориентации на набор':row.counts,'Строк матрицы':row.rows,'Комментарий':row.reason};
   $('inspectBody').innerHTML='<div class="sectionline"><b>'+esc(fileLabel(row))+'</b>'+links(row)+'</div>'+
     (row.archive_note?'<p class="hint">'+esc(row.archive_note)+'</p>':'')+
     '<dl class="paramsList">'+Object.entries(facts).filter(([,v])=>v!=null&&v!=='—').map(([k,v])=>'<dt>'+esc(k)+'</dt><dd>'+esc(Array.isArray(v)?v.join(' / '):v)+'</dd>').join('')+'</dl>'+
     pathRow('Каталог результата',row.output)+(row.command?'<pre class="historyDetails">'+esc(row.command)+'</pre>':'')+
     '<details><summary>Запись запуска в JSON</summary><pre class="historyDetails">'+esc(JSON.stringify(row,null,2))+'</pre></details>';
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
