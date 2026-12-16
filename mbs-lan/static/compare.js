'use strict';
const pinStore='mbs-matrix-curves-v1';
let pins=[];
let drawGeneration=0, plotObserver;
const palette=['#5b4cb3','#167f71','#c26820','#ad4979','#356dba','#688431','#9861ac','#6f6259'];
function seriesColor(index){
 return palette[index]||'hsl('+Math.round(index*137.508%360)+',56%,'+(36+8*(index%3))+'%)';
}
function curveName(r,element){
 return [r.method||'PO',element,r.shape_label||shapes[r.shape]||r.shape,displaySize(r),r.diameter_um!=null?'D '+fmt(r.diameter_um,2)+' мкм':'','λ '+fmt(r.wave,5),r.angles,modeName(r.mode),states[r.state]||r.state,r.host||r.source,r.round!=null?'р. '+r.round:''].filter(Boolean).join(' · ');
}
function savePins(){
 try{localStorage.setItem(pinStore,JSON.stringify(pins.map(({id,element})=>({id,element}))))}catch(_){}
}
async function restoreCurves(){
 let saved;
 try{saved=JSON.parse(localStorage.getItem(pinStore)||'[]')}catch(_){saved=[]}
 if(!Array.isArray(saved))saved=[];
 const allowed=new Set(catalog.map(x=>x.id));
 const data=new Map(),retained=[];
 for(const p of saved){
  if(!p||!allowed.has(p.id)||!/^M[1-4][1-4]$/.test(p.element))continue;
  if(!data.has(p.id))data.set(p.id,api('matrices/'+encodeURIComponent(p.id)).catch(()=>null));
  retained.push(p);
 }
 pins=(await Promise.all(retained.map(async p=>({...p,matrix:await data.get(p.id)})))).filter(p=>p.matrix?.elements[p.element]);
 savePins();renderPins();
}
function renderPins(){
 $('pinnedCurves').innerHTML=pins.map((p,i)=>'<span class="pinned"><span>'+esc(curveName(p.matrix,p.element))+'</span><button type="button" data-remove="'+i+'" aria-label="Убрать кривую '+(i+1)+'">×</button></span>').join('');
 const exists=pins.some(p=>p.id===shownMatrix?.id&&p.element===$('element').value);
 $('pinCurve').disabled=!shownMatrix||!shownMatrix.elements[$('element').value]||exists;
 $('pinCurve').textContent=exists?'Кривая закреплена':'Закрепить выбранную кривую';
}
function angleSeries(item,index,ratio,intervals){
 const m=item.matrix,el=item.element,values=m.elements[el],segments=[];
 for(const [lo,hi] of intervals){
  const x=[],y=[],boundary=[];
  const value=j=>ratio?(values[j]!=null&&m.elements.M11[j]?values[j]/m.elements.M11[j]:null):values[j];
  // Clip the displayed polyline at the requested angles, only between native samples.
  function edge(t,j){
   const a=value(j-1),b=value(j);
   if(!Number.isFinite(a)||!Number.isFinite(b))return;
   const f=(t-m.theta[j-1])/(m.theta[j]-m.theta[j-1]);
   x.push(t);y.push(a+(b-a)*f);boundary.push(' · между узлами');
  }
  for(let j=0;j<m.theta.length;j++){
   const t=m.theta[j];
   if(j&&m.theta[j-1]<lo&&lo<t)edge(lo,j);
   if(lo<=t&&t<=hi){x.push(t);y.push(value(j));boundary.push('')}
   if(j&&hi!==lo&&m.theta[j-1]<hi&&hi<t)edge(hi,j);
   if(t>=hi)break;
  }
  if(y.some(v=>v!=null))segments.push({lo,hi,x,y,boundary});
 }
 return {item,index,segments};
}
function panelChart(series,panels,title,ratio,scale,legend){
 const layout=axes(title,scale,legend),traces=[];
 const space=panels.length>1?.045:0,width=(1-space*(panels.length-1))/panels.length;
 const defaultAxis=layout.xaxis;
 panels.forEach(([lo,hi],i)=>{
  const axis=i?'xaxis'+(i+1):'xaxis';
  layout[axis]={...defaultAxis,domain:[i*(width+space),Math.min(1,i*(width+space)+width)],
   range:lo===hi?[Math.max(0,lo-.25),Math.min(180,hi+.25)]:[lo,hi]};
 });
 for(const {item,index,segments,label} of series){
  let first=true;
  for(const {lo,hi,x,y,boundary} of segments){
   const panel=panels.findIndex(([a,b])=>lo>=a&&hi<=b);
   traces.push({type:'scatter',mode:x.length===1?'markers':'lines',x,y,xaxis:panel?'x'+(panel+1):'x',
    customdata:boundary,name:label,meta:{description:curveName(item.matrix,item.element),id:item.id,method:item.matrix.method||'PO',shape:item.matrix.shape,
     size:item.matrix.size,wave:item.matrix.wave,element:item.element,ratio},legendgroup:item.id+':'+item.element,showlegend:legend&&first,
    line:{width:item.matrix.method==='GO'?3:1.8,color:seriesColor(index),dash:'solid'},
    marker:{color:seriesColor(index),size:7},
    hovertemplate:'θ %{x:.5g}°%{customdata}<br>'+item.element+(ratio?' / M11':'')+' = %{y:.7g}<extra>%{meta.description}</extra>'});
   first=false;
  }
 }
 return {traces,layout};
}
function axes(title,scale,legend){
 return {margin:{l:window.innerWidth<640?52:66,r:16,t:20,b:52},font:{family:'Inter, sans-serif',color:'#35415a'},
  xaxis:{title:{text:'Угол рассеяния θ, градусы'},gridcolor:'#e7eaf2'},
  yaxis:{title:{text:title},type:scale,gridcolor:'#e7eaf2'},showlegend:legend,
  legend:{orientation:'h',y:-.25,x:0,font:{size:11}},hovermode:'closest'};
}
const sizeDefinitions={
 column:'L — длина столбика',bullet:'L — длина шестигранной части буллита',plate:'D — диаметр пластины',
 droxtal:'Dmax — максимальный габарит',arb:'Dmax — максимальный габарит',arb2:'Dmax — максимальный габарит',
 arb3:'Dmax — максимальный габарит',arb4:'Dmax — максимальный габарит',particle15:'Dmax — максимальный габарит',
 bullet_rosette:'Dmax — максимальный габарит всей розетты',uploaded:'Dmax — максимальный габарит'
};
function describeSeries(list){
 const forms=new Map(),methods=new Set(),waves=new Set();
 for(const {item:{matrix:m}} of list){
  const form=m.particle_name||m.shape_label||shapes[m.shape]||m.shape;
  const definition=m.method==='ADDA'?'r_eq — объёмно-эквивалентный радиус, мкм; подписи кривых — ka_eq':sizeDefinitions[m.shape]||'размер частицы';
  if(m.size!=null)forms.set(form,definition+(m.method==='ADDA'?'':', мкм'));
  else if(!forms.has(form))forms.set(form,'размер не указан');
  methods.add(m.method||'PO');waves.add(m.wave);
 }
 const notes=Array.from(forms,([form,definition])=>form+' ('+definition+')');
 if(list.some(s=>s.item.matrix.size==null)&&list.some(s=>s.item.matrix.size!=null))notes.push('прочерк — размер не указан');
 if(waves.size===1)notes.push('λ '+fmt([...waves][0],5)+' мкм');
 return [[...methods].join(' + '),...notes].join(' · ');
}
function updateMatrixLegend(series,plot){
 const box=$('matrixLegend'),nodes=document.createDocumentFragment(),sizes=new Map();
 for(const {item,index,label} of series){
  if(!sizes.has(label))sizes.set(label,{size:item.matrix.size,index,names:[],indices:[]});
  sizes.get(label).names.push(curveName(item.matrix,item.element));
 }
 plot.data.forEach((trace,i)=>sizes.get(trace.name).indices.push(i));
 for(const [label,group] of [...sizes].sort((a,b)=>(a[1].size??Infinity)-(b[1].size??Infinity))){
  const button=document.createElement('button'),swatch=document.createElement('i');
  button.type='button';button.title=group.names.join('\n');button.setAttribute('aria-label',button.title);
  button.setAttribute('aria-pressed','true');
  swatch.style.setProperty('--line',seriesColor(group.index));
  button.append(swatch,label);
  button.onclick=guarded(async()=>{
   const next=button.getAttribute('aria-pressed')!=='true';
   await Plotly.restyle(plot,{visible:next},group.indices);
   button.setAttribute('aria-pressed',String(next));
   launchUI.setSeries(series,plot);
  });
  nodes.append(button);
 }
 box.replaceChildren(nodes);
}
let matchingCurves=[], omitted=new Set(), pendingCurves;
const curveCache=new Map();
function setCurveChoices(list,preserve){
 matchingCurves=[...list].sort((a,b)=>a.size-b.size||a.wave-b.wave);
 if(!preserve)omitted.clear();
 const box=$('curveList');
 box.innerHTML=matchingCurves.map(r=>'<div class="curveChoice"><label><input type="checkbox" value="'+esc(r.id)+'" '+(omitted.has(r.id)?'':'checked')+'>'+esc(curveName(r,''))+'</label><button type="button" class="jobLink" data-launch="'+esc(r.id)+'">Команда</button></div>').join('');
 updateSelectedCount();
}
function updateSelectedCount(){
 const n=matchingCurves.filter(r=>!omitted.has(r.id)).length;
 $('selectedCount').textContent='Расчёты на графике · '+n+' из '+matchingCurves.length;
}
$('curveList').onchange=guarded(async e=>{
 if(!e.target.matches('input'))return;
 if(e.target.checked)omitted.delete(e.target.value);else omitted.add(e.target.value);
 updateSelectedCount();await drawMatrix();
});
for(const [button,select] of [['selectCurves',true],['clearCurves',false]])
 $(button).onclick=guarded(async()=>{omitted=new Set(select?[]:matchingCurves.map(r=>r.id));setCurveChoices(matchingCurves,true);await drawMatrix()});

async function groupCurves(rows,el,signal){
 const output=new Map(),todo=[],feedback=$('curveProgress');
 for(const row of rows){
  const key=JSON.stringify([row.id,row.sha256||row.round,el]);
  if(curveCache.has(key))output.set(row.id,curveCache.get(key));else todo.push({row,key});
 }
 let next=0;
 async function batchWorker(){
  while(next<todo.length){
   const batch=todo.slice(next,next+=8);
   const response=await fetch('/api/curves',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({ids:batch.map(x=>x.row.id),element:el}),signal});
   if(!response.ok)throw Error('Не удалось загрузить кривые ('+response.status+').');
   const values=await response.json();
   for(const {row,key} of batch){
    const d=values[row.id];if(!d)continue;
    const m={...row,theta:d.theta,elements:{M11:d.M11,[el]:d[el]}};
    output.set(row.id,m);curveCache.set(key,m);
    if(curveCache.size>96)curveCache.delete(curveCache.keys().next().value);
   }
   feedback.textContent='Загружено кривых '+output.size+' из '+rows.length;
  }
 }
 await Promise.all([batchWorker(),batchWorker()]);
 return rows.filter(r=>output.has(r.id)).map(r=>({id:r.id,element:el,matrix:output.get(r.id)}));
}
async function drawComparison(){
 $('chartPoints').disabled=true;launchUI.setSeries([]);
 const seq=++drawGeneration,el=$('element').value||'M11',ratio=$('norm').value==='ratio',scale=$('scale').value;
 if(pendingCurves)pendingCurves.abort();
 const controller=pendingCurves=new AbortController();
 renderPins();
 const intervals={};
 const active=opticalMethods.filter(key=>$(key+'Enabled').checked);
 for(const key of active)intervals[key.toUpperCase()]=readMatrixAngles(key);
 const invalid=active.filter(key=>!intervals[key.toUpperCase()]);
 $('angleError').hidden=!invalid.length;
 $('angleError').textContent=invalid.length?'Введите угол или один-два диапазона в пределах 0–180°, например 0–20; 160–180.':'';
 const checked=matchingCurves.filter(r=>!omitted.has(r.id));
 const rows=invalid.length?[]:checked.filter(r=>!r.available_elements||r.available_elements.includes(el));
 let selected;
 try{selected=await groupCurves(rows,el,controller.signal)}catch(err){if(controller.signal.aborted)return;throw err}
 if(seq!==drawGeneration)return;
 const pinState=$('poState').value;
 const visiblePins=pins.filter(p=>intervals[p.matrix.method||'PO']&&
  (p.matrix.method!=='PO'||!pinState||stateGroup(p.matrix.state)===pinState)&&
  !selected.some(q=>p.id===q.id&&p.element===q.element));
 let items=invalid.length?[]:[...selected,...visiblePins];
 if(sharedShapeComparison||commonSizesActive()){
  const eligible=new Set(matchingCurves.map(r=>r.id));
  items=items.filter(p=>eligible.has(p.id));
 }
 if(commonSizesActive()){
  const paired=commonPairs(items,p=>p.matrix,p=>p.element);
  items=items.filter(p=>paired.has(p));
 }
 const sizes=[...new Set(catalog.map(nominalSize))].sort((a,b)=>a-b);
 const colorIndices=new Map(sizes.map((size,i)=>[size,i]));
 const series=items.map(p=>angleSeries(p,colorIndices.get(nominalSize(p.matrix)),ratio,intervals[p.matrix.method||'PO'])).filter(v=>v.segments.length);
 const mixedMethods=new Set(series.map(({item})=>item.matrix.method||'PO')).size>1;
 for(const entry of series){
  const matrix=entry.item.matrix, size=matrix.method==='ADDA'?'ka='+fmt(matrix.xeq,3):fmt(matrix.size,2);
  entry.label=mixedMethods?size+' '+(matrix.method||'PO'):size;
 }
 const messages=[];
 if(!invalid.length&&!items.length){
  if(commonSizesActive())messages.push('Для выбранных параметров нет пары PO и GO с общей формой и размером.');
  else if(!checked.length)messages.push('Выберите метод и расчёты для графика.');
 }
 if(!invalid.length){
  if(selected.length<rows.length)messages.push('Недоступно матриц: '+(rows.length-selected.length));
  if(checked.length>rows.length)messages.push('Элемент '+el+' отсутствует в '+(checked.length-rows.length)+' выбранных матрицах');
  if(items.length>series.length)messages.push('Без данных в выбранных углах: '+(items.length-series.length));
 }
 $('curveProgress').textContent=messages.join(' · ');
 const separate=$('plotMode').value==='separate'&&series.length>0;
 const grid=$('multiPlots'),plot=$('plot');
 await loadPlot();if(seq!==drawGeneration)return;
 if(plotObserver)plotObserver.disconnect();
 $('chartScope').textContent=series.length?describeSeries(series):'';
 $('matrixLegend').replaceChildren();
 for(const child of grid.querySelectorAll('.singlePlot'))if(child.data)Plotly.purge(child);
 $('matrixImageActions').hidden=separate||!series.length;
 grid.replaceChildren();grid.hidden=!separate;plot.hidden=separate||!series.length;
 if(!series.length||separate)Plotly.purge(plot);
 if(!series.length)return;
 if(separate)launchUI.setSeries(series);
 const cfg={responsive:true,displaylogo:false};
 function chart(list,legend){
  const unique=new Set(list.map(p=>p.item.element));
  const title=(unique.size===1?list[0].item.element:'Элементы матрицы')+(ratio?' / M11':list.every(p=>p.item.matrix.method==='ADDA')?', мкм²/ср':'');
  const panels=mergeRanges(list.flatMap(p=>p.segments.map(s=>[s.lo,s.hi])));
  return panelChart(list,panels,title,ratio,separate&&!matrixScaleOverride?elementScale(list[0].item.element):scale,legend);
 }
 if(!separate){
  const {traces,layout}=chart(series,false);
  await Plotly.react(plot,traces,layout,cfg);
  if(seq===drawGeneration){updateMatrixLegend(series,plot);launchUI.setSeries(series,plot);launchUI.bindPlot(plot);$('chartPoints').disabled=false}
  return;
 }
 plotObserver=new IntersectionObserver(entries=>{
  for(const entry of entries){
   const div=entry.target;if(!entry.isIntersecting||seq!==drawGeneration)continue;
   plotObserver.unobserve(div);
   const {traces,layout}=chart([series[Number(div.dataset.index)]],false);
   guarded(async()=>{await Plotly.newPlot(div,traces,layout,cfg);if(seq===drawGeneration)launchUI.bindPlot(div)})();
  }
 },{rootMargin:'300px'});
 series.forEach(({item},i)=>{
  const card=document.createElement('div'),heading=document.createElement('h3'),div=document.createElement('div');
  heading.textContent=curveName(item.matrix,item.element);div.className='singlePlot';
  const actions=document.createElement('div');
  actions.className='imageActions';addChartImageButtons(actions,div,()=>heading.textContent);
  const cmd=document.createElement('button');
  cmd.type='button';cmd.className='secondary';cmd.textContent='Команда запуска';
  cmd.onclick=()=>launchUI.one(item.matrix,item.element);actions.prepend(cmd);
  card.append(heading,actions,div);grid.append(card);
  div.dataset.index=i;div.exportFigure=()=>chart([series[i]],false);plotObserver.observe(div);
 });
 $('chartPoints').disabled=false;
}

$('pinCurve').onclick=guarded(async()=>{
 const el=$('element').value;
 if(!shownMatrix||pins.some(p=>p.id===shownMatrix.id&&p.element===el))return;
 pins.push({id:shownMatrix.id,element:el,matrix:shownMatrix});savePins();await drawMatrix();
});
$('pinnedCurves').onclick=guarded(async e=>{
 const button=e.target.closest('button[data-remove]');if(!button)return;
 pins.splice(Number(button.dataset.remove),1);savePins();await drawMatrix();
});
$('plotMode').onchange=guarded(drawMatrix);
