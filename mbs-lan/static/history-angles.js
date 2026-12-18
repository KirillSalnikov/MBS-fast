'use strict';

function roundChanges(points){
 const shared=points.filter(p=>p.previous);
 const flagged=shared.filter(p=>p.previous[3]);
 const still=flagged.filter(p=>p.unresolved?.length);
 return {
   increased:['N без повторов выросло', shared.filter(p=>p.n>p.previous[1])],
   gained:['Появилась оценка Mij/M11', flagged.filter(p=>!p.unresolved?.length)],
   pending:['Без оценки, N выросло', still.filter(p=>p.n>p.previous[1])],
   unchanged:['Без оценки, N прежнее', still.filter(p=>p.n===p.previous[1])],
   lost:['Пропала оценка Mij/M11', shared.filter(p=>!p.previous[3]&&p.unresolved?.length)]
 };
}

async function showHistoryAngles(root,row,d,seq,snapshot=null){
 const current=()=>seq===inspectorSeq&&dialog.open&&root.isConnected;
 const types={support:['Опорные','#087c78'],guard:['Контрольные','#8595b9'],interpolated:['Только интерполяция','#bd92ca'],
   unknown:['Без разметки','#9a8d7e'],bin:['Интервалы GO','#087c78'],computed:['Рассчитанные','#087c78']};
 try{
   const [{points,seeds}]=await Promise.all([snapshot||api('history/'+row.key+'/angles'),loadPlot()]);
   if(!current())return;
   const statistical=points.some(p=>p.statistical95!=null);
   const factor=seeds||1;
   const width=points.reduce((w,r)=>Math.max(w,r.per_seed?.length||0),0);
   for(const p of points){
     if(p.per_seed){
       p.levels=p.per_seed.map(x=>x*factor);
       p.n=Math.max(...p.levels);
       p.sum=p.levels.reduce((x,y)=>x+y,0);
     }
     const err=statistical?p.statistical95:p.error;
     p.pct=estimatePoint(err,true);
   }
   const unresolved=points.filter(p=>p.unresolved?.length);
   const comparison=snapshot?.comparison;
   const changes=comparison?roundChanges(points):{};
   const measures={};
   if(snapshot)measures.pct='Неопределённость M11 (95%), %';
   if(width){
     measures.n='N без повторов';
     if(width>1)measures.sum='N по всем уровням';
   }
   if(!snapshot&&points.some(p=>p.pct!=null))measures.pct=statistical?'Статистическая оценка 95 %, %':'Ошибка матрицы, %';
   if(points.some(p=>p.m11!=null))measures.m11='M11 в матрице';
   if(points.some(p=>p.s11!=null))measures.s11='S11 в матрице ADDA';
   if(!Object.keys(measures).length){root.remove();return}
   root.innerHTML='<div class="angleBar"><strong>Распределение по углам</strong>'+
     '<select aria-label="Показатель по углам" data-measure>'+Object.entries(measures).map(([v,k])=>option(v,k)).join('')+'</select>'+
     '<select aria-label="Тип углов" data-type></select><button class="secondary" data-reset>Весь диапазон</button>'+
     '<button class="jobLink" data-csv>↓ Углы CSV</button></div>'+
     '<div class="angleKey"></div><div class="anglePlot" aria-label="Зависимость выбранного показателя от угла рассеяния"></div>'+
     '<div class="anglePeaks"></div><details class="angleBins"><summary>Статистика по диапазонам</summary>'+
     '<div class="angleBar"><label>Ширина интервала, ° <input type="number" min="0.001" max="180" step="any" data-step></label>'+
     '<small>Нажмите на диапазон, чтобы увеличить его на графике.</small></div><div class="scrolltable"></div></details>';
   const el=s=>root.querySelector(s),metric=el('[data-measure]'),type=el('[data-type]'),chart=el('.anglePlot');
   if(snapshot){
     const n=seeds?'Показаны суммы по всем наборам ('+fmt(seeds,0)+').':'Число наборов неизвестно. Показаны ориентации на один набор.';
     el('.angleBar').insertAdjacentHTML('afterend','<small class="angleNote">Матрица раунда '+fmt(snapshot.round,0)+' · '+esc(dateTime(snapshot.published))+
       '. Только рассчитанные углы. '+n+' Для N без повторов берётся максимум по уровням, для N по всем уровням — сумма.</small>');
     if(comparison){
       const groups=Object.entries(changes).filter(([,v])=>v[1].length);
       const buttons=groups.map(([key,[label,items]])=>'<button type="button" class="secondary" data-change="'+key+'">'+label+' <b>'+fmt(items.length,0)+'</b></button>').join('');
       el('.angleNote').insertAdjacentHTML('afterend','<section class="roundChanges"><strong>Раунды '+fmt(comparison.round,0)+' → '+fmt(snapshot.round,0)+'</strong> · '+fmt(comparison.common,0)+' общих углов'+
         (comparison.common===points.length&&comparison.total===points.length?'':' из '+fmt(comparison.total,0)+' и '+fmt(points.length,0))+
         '<small>Сравнение по совпадающим θ. N без повторов. Группы могут пересекаться.</small><div>'+buttons+'</div></section>');
       el('.roundChanges').onclick=e=>{
         const button=e.target.closest('[data-change]');
         if(!button)return;
         type.value=type.value===button.dataset.change?'all':button.dataset.change;
         limits=full;draw();
       };
     }
     if(unresolved.length)type.innerHTML=option('unresolved','Без оценки Mij/M11');
   }
   if(row.method==='go'&&measures.m11)metric.value='m11';
   const step=el('[data-step]'),bins=el('.angleBins .scrolltable'),peaks=el('.anglePeaks');
   const start=d.theta[0],end=d.theta[1],span=end-start;
   step.value=[.001,.005,.01,.05,.1,.25,.5,1,2,5,10,15].find(x=>span/x<=15)||15;
   const ints=new Intl.NumberFormat('ru-RU'),pct=new Intl.NumberFormat('ru-RU',{maximumFractionDigits:5}),theta=new Intl.NumberFormat('ru-RU',{maximumFractionDigits:7});
   const deg=x=>theta.format(x)+'°';
   const scientific=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:6,notation:'scientific'});
   const display=(x,m)=>m==='pct'?fmt(x,5)+' %':(m==='m11'||m==='s11')?scientific.format(x):ints.format(x);
   const full=[start-(span||1)*.01,end+(span||1)*.01];
   let data=[],limits=full;
   const zoom=range=>{
     limits=range;
     Plotly.relayout(chart,{'xaxis.range':range,'xaxis.autorange':false});
   };
   function zoomPoint(i){
     const x=data[i].theta;
     const radius=Math.max(x-data[Math.max(0,i-5)].theta,data[Math.min(data.length-1,i+5)].theta-x,span/1000,.000001)*1.1;
     zoom([x-radius,x+radius]);
   }
   function table(){
     const w=step.valueAsNumber,m=metric.value;
     if(!step.validity.valid||!Number.isFinite(w)||Math.ceil(span/w)>2000){
       bins.textContent='Выберите положительный шаг от '+fmt(Math.max(.001,span/2000),6)+'° до 180°.';return;
     }
     const groups=new Map(),last=Math.max(0,Math.ceil(span/w-1e-10)-1);
     for(const p of data){
       const i=Math.max(0,Math.min(last,Math.floor((p.theta-start)/w+1e-10)));
       if(!groups.has(i))groups.set(i,[]);
       groups.get(i).push(p[m]);
     }
     const lines=Array.from(groups,([i,x])=>{
       x.sort((a,b)=>a-b);
       const n=x.length,median=(x[Math.floor((n-1)/2)]+x[Math.floor(n/2)])/2;
       const a=start+i*w,b=Math.min(end,a+w);
       return '<tr><td><button class="jobLink" data-lo="'+a+'" data-hi="'+b+'">'+theta.format(a)+' – '+deg(b)+'</button></td>'+
         [ints.format(n),display(x[0],m),display(median,m),display(x[n-1],m)].map(v=>'<td>'+v+'</td>').join('')+'</tr>';
     });
     bins.innerHTML='<table class="runAngleTable"><thead><tr><th>Углы θ</th><th>Точек</th><th>Мин.</th><th>Медиана</th><th>Макс.</th></tr></thead><tbody>'+lines.join('')+'</tbody></table>';
   }
   function draw(){
     const m=metric.value,isN=m==='n'||m==='sum',eligible=points.filter(p=>p[m]!=null);
     const kinds=Object.keys(types).filter(k=>eligible.some(p=>p.kind===k));
     const old=type.value;
     type.innerHTML=option('all',isN?'Все рассчитанные':'Все углы')+kinds.map(k=>option(k,types[k][0])).join('');
     const missing=eligible.filter(p=>p.unresolved?.length);
     if(missing.length)type.insertAdjacentHTML('beforeend',option('unresolved','Без оценки Mij/M11 · '+ints.format(missing.length)));
     const subsets={unresolved:missing};
     for(const [key,[label,items]] of Object.entries(changes)){
       const group=items.filter(p=>p[m]!=null);
       if(!group.length)continue;
       subsets[key]=group;
       type.insertAdjacentHTML('beforeend',option(key,label+' · '+ints.format(group.length)));
     }
     if(kinds.includes(old)||subsets[old]?.length)type.value=old;
     type.hidden=kinds.length<=1&&!missing.length&&Object.keys(subsets).length===1;
     data=subsets[type.value]||eligible.filter(p=>type.value==='all'||type.value===p.kind);
     for(const b of root.querySelectorAll('[data-change]'))b.setAttribute('aria-pressed',String(type.value===b.dataset.change));
     if(snapshot)el('[data-csv]').textContent='↓ CSV · '+ints.format(data.length);
     const sorted=data.map(p=>p[m]).sort((a,b)=>a-b),max=sorted.at(-1),min=sorted[0];
     const ids=[];
     data.forEach((p,i)=>{if(p[m]===max)ids.push(i)});
     const highlight=max!==min;
     const traces=[],legend=[];
     function trace(label,color,rows,peak){
       if(!rows.length)return;
       traces.push({type:'scatter',mode:'markers',name:label,x:rows.map(p=>p.theta),y:rows.map(p=>p[m]),
         marker:{color,size:peak?9:5,opacity:peak?1:.8},hovertemplate:'<b>θ = %{x:.7f}°</b><br>%{text}<extra></extra>',
         text:rows.map(p=>[types[p.kind][0],p.n!=null?'N без повторов '+ints.format(p.n):'',p.phi!=null?'Азимуты φ '+ints.format(p.phi):'',
           p.sum!=null&&width>1?'N по уровням '+ints.format(p.sum):'',p.m11!=null?'M11 '+scientific.format(p.m11):'',p.s11!=null?'S11 '+scientific.format(p.s11):'',
           p.previous?'Раунд '+comparison.round+' · N '+ints.format(p.previous[1])+' · M11 (95%) '+pct.format(100*p.previous[0])+' %':'',
           p.unresolved?.length?'Нет оценки Mij/M11':'',
           p.pct!=null?(snapshot?'M11 · 95% · ':statistical?'Стат. 95 % · ':'Ошибка ')+pct.format(p.pct)+' %':''].filter(Boolean).join('<br>'))});
     }
     for(const kind of kinds){
       const list=data.filter(p=>p.kind===kind);
       if(!list.length)continue;
       const [label,color]=types[kind];
       legend.push('<span style="--key:'+color+'">'+label+' · '+ints.format(list.length)+'</span>');
       trace(label,color,list.filter(p=>!highlight||p[m]!==max),false);
     }
     if(highlight){
       trace('Максимум','#d24426',ids.map(i=>data[i]),true);
       legend.push('<span style="--key:#d24426">Максимум · '+ints.format(ids.length)+'</span>');
     }
     el('.angleKey').innerHTML=legend.join('')+(isN&&!seeds?'<b>На один набор</b>':'');
     const log=(isN||m==='m11'||m==='s11')&&min>0&&highlight;
     const y={type:log?'log':'linear',fixedrange:true,gridcolor:'#e2e8f0',automargin:true,nticks:7};
     if(isN&&log){
       const distinct=Array.from(new Set(sorted));
       if(distinct.length<=10&&distinct.every((x,i)=>!i||x/distinct[i-1]>1.24)){
         y.tickmode='array';y.tickvals=distinct;y.ticktext=distinct.map(x=>ints.format(x));
       }else y.dtick=Math.log10(2)*Math.max(1,Math.ceil(Math.log2(max/min)/8));
     }
     if(m==='pct')y.ticksuffix='%';
     const layout={height:288,margin:{l:54,r:12,t:12,b:42},hovermode:'closest',showlegend:false,
       font:{size:11,color:'#455a70'},plot_bgcolor:'#f8fafc',dragmode:'zoom',hoverlabel:{align:'left'},
       xaxis:{range:limits,ticksuffix:'°',gridcolor:'#e2e8f0',zeroline:false},yaxis:y};
     const threshold=snapshot?100:statistical?100*d.statistical_budget:d.epsilon!=null?100*d.epsilon:row.target_percent;
     if(m==='pct'&&threshold>0&&(snapshot?max>=100:statistical||threshold<max*2)){
       el('.angleKey').insertAdjacentHTML('beforeend','<span style="--key:#b34b36">'+(snapshot?'Порог включения нуля в интервал M11 · ':'Допуск ')+fmt(threshold,5)+' %</span>');
       layout.shapes=[{type:'line',xref:'paper',x0:0,x1:1,y0:threshold,y1:threshold,line:{dash:'dot',color:'#b34b36'}}];
       y.range=[0,Math.max(max,threshold)*1.08];
     }
     Plotly.react(chart,traces,layout,{responsive:true,displayModeBar:false,displaylogo:false}).catch(err=>{
       if(current())chart.textContent='Не удалось построить график. '+err.message;
     });
     peaks.innerHTML='<b>'+ (highlight?'Максимум ':'На всех углах ')+display(max,m)+'</b>'+
       (highlight?'<div>'+ids.slice(0,12).map(i=>'<button class="jobLink" data-peak="'+i+'">'+deg(data[i].theta)+'</button>').join('')+
        (ids.length>12?'<small>Ещё '+ints.format(ids.length-12)+' в CSV</small>':'')+'</div>':'');
     table();
     if(snapshot){
       let detail=el('.angleRows');
       if(!detail){
         root.insertAdjacentHTML('beforeend','<details class="angleRows angleBins"><summary></summary><div class="scrolltable"></div></details>');
         detail=el('.angleRows');
         detail.onclick=e=>{
           const i=e.target.dataset.pick;
           if(i!=null){zoomPoint(+i);chart.scrollIntoView({block:'nearest'})}
         };
       }
       const top=data.map((p,i)=>i).sort((a,b)=>data[b].pct-data[a].pct).slice(0,100);
       detail.querySelector('summary').textContent='Углы по убыванию неопределённости M11 · '+ints.format(top.length)+' из '+ints.format(data.length);
       detail.querySelector('.scrolltable').innerHTML='<table class="runAngleTable"><thead><tr><th>Угол θ</th><th>M11 · 95%</th><th>N без повторов</th>'+(comparison?'<th>M11 · 95% ранее</th><th>N ранее</th>':'')+'<th>N по уровням</th><th>φ</th><th>Без оценки Mij/M11</th></tr></thead><tbody>'+
         top.map(i=>{
           const p=data[i];
           return '<tr><td><button class="jobLink" data-pick="'+i+'">'+deg(p.theta)+'</button></td><td>'+display(p.pct,'pct')+'</td><td>'+fmt(p.n,0)+'</td>'+(comparison?'<td>'+(p.previous?display(p.previous[0]*100,'pct'):'—')+'</td><td>'+fmt(p.previous?.[1],0)+'</td>':'')+'<td>'+fmt(p.sum,0)+'</td><td>'+fmt(p.phi,0)+'</td><td>'+fmt(p.unresolved?.length||0,0)+'</td></tr>';
         }).join('')+'</tbody></table>';
     }
   }
   metric.onchange=type.onchange=draw;
   step.oninput=table;
   el('[data-reset]').onclick=()=>zoom(full);
   peaks.onclick=e=>{if(e.target.dataset.peak!=null)zoomPoint(+e.target.dataset.peak)};
   bins.onclick=e=>{
     const {lo,hi}=e.target.dataset;
     if(lo!=null&&+hi>+lo){zoom([+lo,+hi]);chart.scrollIntoView({block:'nearest'})}
   };
   el('[data-csv]').onclick=()=>{
     const scope=seeds?'all_seeds':'per_seed';
     const headers=['theta_deg','kind',measures.s11?'S11_output':'M11_output',statistical?'statistical95_pct':'error_output_pct','N_distinct_'+scope,'N_sum_'+scope,'phi_points','seed_count',
       ...Array.from({length:width},(_,i)=>'N_level'+i+'_'+scope)];
     if(snapshot){
       headers.splice(2,2,'M11_relative95_pct','unresolved_numerators','round');
     }
     if(comparison)headers.push('previous_round','previous_M11_relative95_pct','previous_N_distinct','previous_N_sum','previous_unresolved');
     const lines=snapshot?data.map(p=>{
       const values=[p.theta,p.kind,p.pct,(p.unresolved||[]).join('|'),snapshot.round,p.n,p.sum,p.phi,seeds,...(p.levels||Array(width).fill(null))];
       if(comparison)values.push(...(p.previous?[comparison.round,p.previous[0]*100,p.previous[1],p.previous[2],Number(p.previous[3])]:Array(5).fill(null)));
       return values.join(',');
     }):points.map(p=>[p.theta,p.kind,p.m11??p.s11,p.pct,p.n,p.sum,p.phi,seeds,...(p.levels||Array(width).fill(null))].join(','));
     const link=document.createElement('a');
     link.href=URL.createObjectURL(new Blob([[headers.join(','),...lines].join('\r\n')],{type:'text/csv;charset=utf-8'}));
     link.download='angles_'+row.key+(snapshot?'_round'+snapshot.round+'_'+type.value:'')+'.csv';link.click();setTimeout(()=>URL.revokeObjectURL(link.href),30000);
   };
   draw();
   chart.on('plotly_relayout',e=>{
     if(e['xaxis.range[0]']!=null)limits=[e['xaxis.range[0]'],e['xaxis.range[1]']];
     if(e['xaxis.autorange'])limits=full;
   });
   dialog.addEventListener('close',()=>Plotly.purge(chart),{once:true});
 }catch(err){
   if(current())root.textContent='Угловая статистика недоступна. '+err.message;
 }
}

// Leave zoom and filtering intact while the queue refreshes above the chart.
function updateLiveAngles(job,seq){
 const view=$('liveAngles'),panel=$('jobProgress'),live=job.live||{};
 if(!view||!panel)return;
 const available=job.state==='running'&&job.method!=='go'&&job.method!=='adda'&&live.matrix_round!=null&&live.published;
 if(!available){
   view.hidden=true;return;
 }
 view.hidden=false;
 if(!view.firstChild){
   view.innerHTML='<button class="secondary" type="button" data-load></button><span role="status"></span><div class="historyAngles" hidden></div>';
 }
 const btn=view.querySelector('[data-load]'),note=view.querySelector('[role=status]'),root=view.querySelector('.historyAngles');
 const {host,job:id}=panel.dataset;
 const loaded=view.dataset.published;
 const newer=loaded&&+loaded!==live.published;
 btn.textContent=loaded?(newer?'Показать новую матрицу · раунд '+fmt(live.matrix_round,0):root.hidden?'Показать график по углам':'Скрыть график по углам'):
   (live.angles?'Разобрать углы без оценки Mij/M11 · '+fmt(live.angles.count,0):'Показать точность и ориентации по углам');
 if(!btn.disabled&&loaded&&!note.dataset.error)note.textContent=newer?'Открыт предыдущий снимок.':'';
 btn.onclick=async()=>{
   if(loaded&&!newer){
     root.hidden=!root.hidden;
     if(!root.hidden&&root.querySelector('.anglePlot'))Plotly.Plots.resize(root.querySelector('.anglePlot'));
     updateLiveAngles(job,seq);return;
   }
   btn.disabled=true;delete note.dataset.error;note.textContent='Читаю таблицу точности…';
   try{
     const [snap]=await Promise.all([api('jobs/'+encodeURIComponent(host)+'/'+encodeURIComponent(id)+'/angles'),loadPlot()]);
     if(seq!==inspectorSeq||!view.isConnected||!dialog.open)return;
     const chart=root.querySelector('.anglePlot');
     if(chart)Plotly.purge(chart);
     root.hidden=false;
     const points=snap.points;
     await showHistoryAngles(root,{key:host+'_'+id},{theta:[points[0].theta,points.at(-1).theta]},seq,snap);
     if(root.querySelector('.anglePlot'))view.dataset.published=snap.published;
     note.textContent='';
   }catch(e){note.dataset.error='1';note.textContent=e.message}
   finally{
     btn.disabled=false;
     if(seq===inspectorSeq&&view.isConnected)updateLiveAngles(queue.find(r=>r.host===host&&r.id===id)||job,seq);
   }
 };
}
