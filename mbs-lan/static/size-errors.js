'use strict';
// Duplicate abscissae are ambiguous when two runs have different ordinates.
function sizeNodes(points){
 const sorted=[...points].sort((a,b)=>a.x-b.x);
 const nodes=[];
 for(const point of sorted){
  const last=nodes.at(-1);
  if(last&&last.x===point.x){
   if(last.value!==point.value)last.value=null;
  }else nodes.push({x:point.x,value:point.value,id:point.id});
 }
 return nodes;
}
function sizeMatchMode(){
 const type=$('poleMatch').value;
 if(type!=='auto')return type;
 return ['M11','Cext','Csca','Qext','Qsca','projected_area','integral_M11','LR'].includes(poleDataset.element)?'log':'linear';
}
function sizeReference(nodes,x,mode){
 let lo=0,hi=nodes.length;
 while(lo<hi){
  const mid=(lo+hi)>>1;
  if(nodes[mid].x<x)lo=mid+1;else hi=mid;
 }
 const a=nodes[lo-1],b=nodes[lo];
 for(const p of [b,a]){
  if(p&&Math.abs(p.x-x)<=1e-10*Math.max(Math.abs(x),Math.abs(p.x))){
   return p.value===null?null:{value:p.value,lower:p,upper:p,mode:'exact'};
  }
 }
 if(!a||!b||mode==='exact'||a.value===null||b.value===null)return null;
 let value;
 if(mode==='log'){
  if(Math.min(a.x,a.value,b.value)<=0)return null;
  const t=Math.log(x/a.x)/Math.log(b.x/a.x);
  value=Math.exp((1-t)*Math.log(a.value)+t*Math.log(b.value));
 }else value=a.value+(b.value-a.value)*(x-a.x)/(b.x-a.x);
 return Number.isFinite(value)?{value,lower:a,upper:b,mode}:null;
}
function sizeDifference(points,reference,mode){
 const pairs=[];
 let diff=0,den=0,exact=0,ambiguous=0;
 const nodes=sizeNodes(points);
 for(const p of nodes){
  if(p.value===null)ambiguous++;
  const ref=sizeReference(reference,p.x,mode);
  if(!ref||p.value===null){pairs.push(null);continue}
  const signed=p.value-ref.value,absolute=Math.abs(signed);
  const relative=ref.value===0?null:100*absolute/Math.abs(ref.value);
  if(ref.mode==='exact')exact++;
  diff=Math.hypot(diff,signed);den=Math.hypot(den,ref.value);
  pairs.push({...p,ref,signed,absolute,relative});
 }
 const matched=pairs.filter(Boolean);
 return {pairs,matched,exact,ambiguous,relativeL2:den>0?100*diff/den:null};
}
function sizeIntervals(pairs,threshold){
 const spans=[];
 let current=null;
 for(const p of pairs){
  if(p?.relative==null||p.relative>threshold){current=null;continue}
  if(!current){current={lo:p.x,hi:p.x,n:0};spans.push(current)}
  current.hi=p.x;current.n++;
 }
 return spans;
}

let sizeGroups=[],sizeReport=[],sizeViewport=null,sizeDrawing=0;
function resetSizeErrors(){
 sizeDrawing++;sizeGroups=[];sizeReport=[];sizeViewport=null;
 $('poleErrorsPanel').hidden=true;$('poleErrorDownload').disabled=true;
}
function setSizeGroups(rows,traces){
 const byName=new Map();
 for(const r of rows){
  const name=poleSeriesName(r);
  if(!byName.has(name))byName.set(name,{name,method:r.method,wave:r.wave,points:[],
   color:traces.find(t=>t.name===name)?.line.color});
  byName.get(name).points.push(r);
 }
 sizeGroups=[...byName.values()];
 const enabled=sizeGroups.length>=2;
 $('poleErrorsPanel').hidden=!enabled;
 if(!enabled)return;
 const picker=$('poleBaseline'),previous=picker.value;
 picker.innerHTML=sizeGroups.map(g=>option(g.name,g.name)).join('');
 const preferred=['ScIce','ADDA','GO','IITM','PO'].map(method=>sizeGroups.find(g=>g.method===method&&g.wave===Number(poleDataset.wave))).find(Boolean);
 picker.value=byName.has(previous)?previous:preferred?.name||sizeGroups[0].name;
 picker.title=picker.value;
 const plot=$('polePlot');
 if(!plot.sizeZoomListener){
  plot.sizeZoomListener=true;
  plot.on('plotly_relayout',event=>syncSizeAxis(event,'poleErrorPlot'));
 }
 return drawSizeErrors();
}
let sizeSync=false;
async function syncSizeAxis(event,target){
 if(sizeSync||$('poleErrorsPanel').hidden||$(target).hidden||!$(target).data)return;
 const range=event['xaxis.range']||[event['xaxis.range[0]'],event['xaxis.range[1]']];
 if(!event['xaxis.autorange']&&!range.every(Number.isFinite))return;
 sizeSync=true;
 try{
  sizeViewport=event['xaxis.autorange']?null:range;
  if(!sizeViewport&&target==='polePlot')await Plotly.relayout(target,{'xaxis.autorange':true});
  await Plotly.relayout(sizeViewport?target:'poleErrorPlot',{'xaxis.range':sizeViewport||[...$('polePlot')._fullLayout.xaxis.range],'xaxis.autorange':false});
 }finally{sizeSync=false}
}
function sizeStat(v){
 return Number.isFinite(v)?Number(v.toPrecision(5)).toLocaleString('ru-RU',{maximumSignificantDigits:5}):'—';
}
function sizeSummary(groups){
 const limits=[1,5,10];
 const counts=groups.map(g=>{
  const defined=g.matched.filter(p=>p.relative!=null);
  const hits=limits.map(t=>defined.length?defined.filter(p=>p.relative<=t).length+' / '+defined.length:'—');
  const label=g.matched.length?g.matched.length+' / '+g.pairs.length:'Нет общих точек';
  return '<tr><td>'+esc(g.name)+'</td>'+[label,g.exact,g.matched.length-g.exact,sizeStat(g.relativeL2),...hits].map(x=>'<td>'+x+'</td>').join('')+'</tr>';
 });
 $('poleErrorSummary').innerHTML='<table><thead><tr>'+['Линия','Сравнено','В узлах','Интерп.','L₂, %','≤ 1%','≤ 5%','≤ 10%'].map(s=>'<th>'+s+'</th>').join('')+'</tr></thead><tbody>'+counts.join('')+'</tbody></table>';
 $('poleIntervals').innerHTML=groups.map(g=>'<p><b>'+esc(g.name)+'</b></p>'+limits.map(t=>{
  const spans=sizeIntervals(g.pairs,t);
  return '<p>'+t+'% · '+(spans.map(s=>s.n===1?sizeStat(s.lo):sizeStat(s.lo)+'–'+sizeStat(s.hi)+' ('+s.n+')').join(' / ')||'—')+'</p>';
 }).join('')).join('');
}
async function drawSizeErrors(){
 const gen=++sizeDrawing;
 const picker=$('poleBaseline'),base=sizeGroups.find(g=>g.name===picker.value);
 if(!base||sizeGroups.length<2)return;
 picker.title=picker.value;
 const kind=$('poleErrorKind').value,tolerance=Number($('poleTolerance').value);
 const mode=sizeMatchMode(),ref=sizeNodes(base.points),others=$('poleOtherWaves');
 others.parentElement.hidden=sizeGroups.every(g=>g.wave===base.wave);
 $('poleTolerance').parentElement.hidden=kind!=='relative';
 const targets=sizeGroups.filter(g=>g!==base&&(others.checked||g.wave===base.wave));
 sizeReport=targets.map(g=>({...g,...sizeDifference(g.points,ref,mode)}));
 const plot=$('poleErrorPlot'),traces=[];
 const notes=['Эталон — '+base.name+'.','Сопоставление только внутри диапазона эталона.'];
 if(!targets.length)notes.push('Нет другой линии на этой длине волны.');
 if(targets.some(g=>g.wave!==base.wave))notes.push('Сравниваются разные длины волн.');
 notes.push(({log:'Интерполяция по log X и log Y для положительных значений.',linear:'Линейная интерполяция по X.',exact:'Только совпадающие размеры.'})[mode]);
 if(ref.some(p=>p.value===null)||sizeReport.some(g=>g.ambiguous))notes.push('Неоднозначные повторы размера пропущены.');
 if(sizeReport.some(g=>g.matched.some(p=>!p.ref.value)))notes.push('Есть нули эталона. Для них доступно абсолютное расхождение.');
 for(const g of sizeReport){
  if(!g.matched.some(p=>p[kind]!=null))continue;
  traces.push({name:g.name,mode:'lines+markers',line:{color:g.color,width:2},marker:{size:6},connectgaps:false,
   x:g.pairs.map(p=>p?.x??null),y:g.pairs.map(p=>p?.[kind]??null),
   customdata:g.pairs.map(p=>p?[p.value,p.ref.value,p.ref.mode==='exact'?'Узел эталона':'Интерполяция по X',p.ref.lower.x,p.ref.upper.x]:[]),
   hovertemplate:'X = %{x:.7g}<br>Значение = %{customdata[0]:.7g}<br>Эталон = %{customdata[1]:.7g}<br>%{customdata[2]} · %{customdata[3]:.7g}–%{customdata[4]:.7g}<br>Расхождение = %{y:.6g}'+(kind==='relative'?'%':'')+'<extra>%{fullData.name}</extra>'});
 }
 const matched=sizeReport.some(g=>g.matched.length);
 if(!traces.length&&targets.length)notes.push(matched?'Нет определённых значений для этой шкалы.':'Нет общих размеров при выбранном способе сопоставления.');
 $('poleErrorStatus').textContent=notes.join(' ');
 $('poleErrorDownload').disabled=!matched;
 $('poleErrorImages').hidden=plot.hidden=!traces.length;
 $('poleRanges').hidden=!matched;
 $('poleErrorSummary').hidden=!targets.length;
 sizeSummary(sizeReport);
 if(!traces.length)return;
 const label={relative:'|Δ| / |эталон|, %',absolute:'|Δ|',signed:'Δ'}[kind];
 const layout=axes(label,'linear',true);
 layout.height=340;layout.xaxis.title.text=poleXTitle();
 layout.xaxis.type=$('poleXScale').value;
 layout.xaxis.range=sizeViewport||[...$('polePlot')._fullLayout.xaxis.range];
 layout.xaxis.autorange=false;layout.xaxis.automargin=true;layout.yaxis.automargin=true;
 if(kind!=='signed')layout.yaxis.rangemode='tozero';
 if(kind==='relative'){
  layout.shapes=[{type:'line',xref:'paper',x0:0,x1:1,y0:tolerance,y1:tolerance,line:{color:'#bb4f25',dash:'dot',width:1.6}}];
 }
 plot.dataset.title=poleDataset.title+' · '+label+' · '+base.name;
 await Plotly.react(plot,traces,layout,{responsive:true,displaylogo:false});
 if(gen!==sizeDrawing)return;
 if(!plot.sizeZoomListener){
  plot.sizeZoomListener=true;
  plot.on('plotly_relayout',event=>syncSizeAxis(event,'polePlot'));
 }
}
function exportSizeErrors(){
 const d=poleDirection(),base=$('poleBaseline').value;
 const parts=[poleTSV(['shape','parameter','theta_deg','x_axis','x','series','id','value','reference','reference_value','reference_sampling','x_left','x_right','id_left','id_right','delta','abs_delta','relative_pct','series_L2_pct'])];
 for(const g of sizeReport)for(const p of g.matched){
  parts.push(poleTSV([poleDataset.shape,d.label,d.theta,poleXTitle(),p.x,g.name,p.id,p.value,base,p.ref.value,p.ref.mode,p.ref.lower.x,p.ref.upper.x,p.ref.lower.id,p.ref.upper.id,p.signed,p.absolute,p.relative,g.relativeL2]));
 }
 poleSave(parts,'errors_'+(d.angular?d.theta+'deg':'values'));
}
for(const id of ['poleBaseline','poleErrorKind','poleTolerance','poleMatch','poleOtherWaves'])$(id).onchange=guarded(async()=>{
 $('poleLink').hidden=true;await drawSizeErrors();
 if(id==='poleMatch')await drawSizeHeat();
});
$('poleErrorDownload').onclick=guarded(exportSizeErrors);
