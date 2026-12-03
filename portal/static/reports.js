'use strict';
let reportSerial=0;
async function renderReport(){
 const seq=++reportSerial,period=$('reportPeriod').value,data=await api('report/'+period);
 if(seq!==reportSerial||tab!=='report')return;
 const date=t=>new Date(t*1000).toLocaleString('ru-RU',{timeZone:'Asia/Tomsk',day:'numeric',month:'short',year:'numeric',hour:'2-digit',minute:'2-digit'});
 $('reportDates').textContent=(data.since?date(data.since)+' — ':'По состоянию на ')+date(data.until)+' · Томск';
 const groups=new Map(),waves=[...new Set(data.cells.map(c=>c.wave))].sort((a,b)=>a-b);
 for(const c of data.cells){
  const key=JSON.stringify([c.shape,c.label]);if(!groups.has(key))groups.set(key,new Map());groups.get(key).set(c.wave,c);
 }
 $('reportMetrics').innerHTML=[['Расчётов',data.tasks],['Форм частиц',groups.size],['Длин волн',waves.length]].map(([l,v])=>'<div class="stat"><span>'+l+'</span><strong>'+v+'</strong></div>').join('');
 $('reportTable').innerHTML=!groups.size?'<p>За этот период завершённых расчётов нет.</p>':'<table class="completionTable"><thead><tr><th scope="col">Форма</th>'+waves.map(w=>'<th scope="col">λ '+fmt(w,5)+' мкм</th>').join('')+'</tr></thead><tbody>'+[...groups].map(([key,group])=>{
  const [shape,label]=JSON.parse(key);
  return '<tr><th scope="row">'+esc(label)+'</th>'+waves.map(w=>{
   const c=group.get(w);return c?'<td><b>'+c.sizes.length+' разм.</b><small>'+c.sizes.map(v=>fmt(v,8)).join(' · ')+' мкм</small><small>'+c.count+' расч.</small></td>':'<td class="muted">—</td>';
  }).join('')+'</tr>';
 }).join('')+'</tbody></table>';
 $('reportNotes').textContent='Учтены завершённые задачи и итоговые архивные матрицы. В ячейке каждый размер приведён один раз. '+(data.undated?'Для '+data.undated+' результатов точное время завершения неизвестно. Они входят только в «За всё время».':'');
}
$('reportPeriod').onchange=guarded(renderReport);
