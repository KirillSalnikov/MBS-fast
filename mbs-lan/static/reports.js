'use strict';
let reportSerial=0;
function reportCell(c){
 if(!c)return '<td class="muted">—</td>';
 const done=c.completed||[{sizes:c.sizes}],live=c.running||[];
 const modes=new Set([...done,...live].map(a=>a.mode).filter(Boolean));
 function band(a){
  const [lo,hi]=a.angles||[];
  const range=lo==null?'Углы не указаны':lo===hi?fmt(lo,4)+'°':fmt(lo,4)+'–'+fmt(hi,4)+'°';
  const mode=a.mode==='incoherent'?' · некогерентно':modes.size>1&&a.mode==='coherent'?' · когерентно':'';
  return '<div class="reportBand"><strong>'+range+mode+'</strong><span>'+a.sizes.map(v=>fmt(v,8)).join(' · ')+' мкм</span></div>';
 }
 return '<td><div class="reportTotals">'+c.count+' расч. · '+c.sizes.length+' разм.</div>'+
   done.map(band).join('')+(live.length?'<div class="reportLive"><b>Ещё в работе</b>'+live.map(band).join('')+'</div>':'')+'</td>';
}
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
 const imgShapes=['bullet','arb','droxtal','bullet_rosette','column','plate','bullet_rosette_joined','rosette_separate','two_columns','fixed_aggregate','rosette_custom'];
 $('reportTable').innerHTML=!groups.size?'<p>За этот период завершённых расчётов нет.</p>':'<table class="completionTable"><thead><tr><th scope="col">Форма</th>'+waves.map(w=>'<th scope="col">λ '+fmt(w,5)+' мкм</th>').join('')+'</tr></thead><tbody>'+[...groups].map(([key,group])=>{
  const [shape,label]=JSON.parse(key);
  return '<tr><th scope="row">'+(imgShapes.includes(shape)?'<img alt="" src="/static/shapes/'+shape+'.png">':'')+esc(label)+'</th>'+waves.map(w=>{
   return reportCell(group.get(w));
  }).join('')+'</tr>';
 }).join('')+'</tbody></table>';
 $('reportNotes').textContent='Каждый диапазон углов считается отдельной задачей. '+(data.cells.some(c=>c.running?.length)?'В блоке «Ещё в работе» показаны текущие расчёты тех же размеров. Они не входят в итог. ':'')+(data.undated?'Для '+data.undated+' результатов точное время завершения неизвестно. Они входят только в «За всё время».':'');
}
$('reportPeriod').onchange=guarded(renderReport);
