'use strict';
let poleCatalog=[], poleRows=[], poleSelection=[], poleErrors=[], poleGeneration=0;
let poleDataset=null, poleRender=0, poleGridRows=[];
const poleKeys=Array.from({length:16},(_,i)=>'M'+(1+Math.floor(i/4))+(1+i%4));
const poleProps={
 Cext:'Cext · ослабление, мкм²',Csca:'Csca · рассеяние, мкм²',Cabs:'Cabs · поглощение, мкм²',
 Qext:'Qext · эффективность ослабления',Qsca:'Qsca · эффективность рассеяния',Qabs:'Qabs · эффективность поглощения',
 projected_area:'Площадь проекции, мкм²',integral_M11:'∫ M11 dΩ, мкм²',g:'g · параметр асимметрии',
 g2:'g₂ · второй момент Лежандра',albedo:'ω₀ · альбедо однократного рассеяния',transport:'Транспортное сечение, мкм²',
 LR:'LR · лидарное отношение, ср',LDR:'LDR · деполяризация при 180°'
};
const poleReferenceKeys=['M11','M22','Cext','Qext','projected_area','LR','LDR'];
const poleWavesEnabled=new Map(),poleReferenceCache=new Map();
$('poleElement').innerHTML='<optgroup label="Элементы матрицы">'+poleKeys.map(k=>option(k,k)).join('')+
 '</optgroup><optgroup label="Интегральные и лидарные параметры">'+Object.entries(poleProps).map(([v,label])=>option(v,label)).join('')+'</optgroup>';
function setPoleExportsDisabled(disabled){
 for(const button of document.querySelectorAll('[data-grapher-export="pole"]'))button.disabled=disabled||button.dataset.busy==='1';
 $('poleImageActions').hidden=disabled;
}
function poleOptions(id,values,label,preferred){
 const el=$(id),prior=el.value;
 el.innerHTML=[...new Set(values)].sort(compareOptions).map(v=>option(v,label(v))).join('');
 for(const v of [prior,preferred])if([...el.options].some(o=>o.value===String(v))){el.value=v;break}
}
function poleMethods(){
 const method=$('poleMethod').value;
 return poleCatalog.filter(r=>method==='compare'?r.method!=='ScIce':method.split('+').includes(r.method));
}
async function openPole(){
 poleCatalog=await api('size-series/catalog');
 poleReferenceCache.clear();
 for(const opt of $('poleMethod').options)opt.disabled=opt.value!=='compare'&&!poleCatalog.some(r=>opt.value.split('+').includes(r.method));
 if($('poleMethod').selectedOptions[0].disabled)$('poleMethod').value=[...$('poleMethod').options].find(o=>!o.disabled)?.value||'';
 if(await restoreSizeLink())return;
 await poleShapes();
}
async function poleShapes(){
 const rows=poleMethods();
 poleOptions('poleShape',rows.map(r=>r.shape),v=>rows.find(r=>r.shape===v).shape_label||shapes[v]||v,'droxtal');
 await poleWaves();
}
async function poleWaves(){
 poleOptions('poleWave',poleMethods().filter(r=>r.shape===$('poleShape').value).map(r=>r.wave),v=>fmt(v,5),'0.532');
 await loadPole();
}
function poleControls(query){
 const {shape,wave,method,element}=query, angular=poleKeys.includes(element), alone=method==='ScIce';
 $('poleGridDownload').hidden=!angular||alone;
 $('poleNorm').parentElement.hidden=!angular;
 const methods=poleMethods().filter(r=>r.shape===shape&&r.wave===Number(wave)).map(r=>r.method);
 $('poleState').parentElement.hidden=!methods.includes('PO');
 const controls=$('poleCompareMethods');
 controls.hidden=method!=='compare';
 if(controls.dataset.scope!==shape+'/'+wave+'/'+method){
  controls.dataset.scope=shape+'/'+wave+'/'+method;
  controls.innerHTML='<strong>Линии расчётов</strong>'+['PO','GO','ADDA','IITM'].map(m=>{
   const available=methods.includes(m);
   return '<label title="'+(available?'':'В базе нет матриц этой формы и длины волны')+'"><input type="checkbox" value="'+m+'" '+(available?'checked':'disabled')+'>'+m+'</label>';
  }).join('');
 }
 const metric=$('poleMetric');
 metric.querySelector('[value=native]').disabled=methods.some(m=>['IITM','ADDA'].includes(m));
 if(metric.dataset.method!==method){
  metric.dataset.method=method;
  metric.value=['compare','ADDA','IITM'].includes(method)?'xeq':'native';
 }
 if(metric.selectedOptions[0].disabled)metric.value='xeq';
 $('poleModel').hidden=true;
 $('poleSizeLabel').parentElement.hidden=alone;
 $('poleFull').parentElement.hidden=alone;
 $('poleOverlay').hidden=alone;
 $('poleAngles').hidden=!angular||alone;
 for(const o of $('poleElement').options){
  o.disabled=alone&&!poleReferenceKeys.includes(o.value);
 }
 const waves=poleCatalog.filter(r=>r.shape===shape&&r.method==='ScIce').map(r=>r.wave);
 const key=shape+'/'+wave;
 if(!poleWavesEnabled.has(key))poleWavesEnabled.set(key,new Set([Number(wave)]));
 const enabled=poleWavesEnabled.get(key);
 $('poleRefs').innerHTML=[...new Set(waves)].sort((a,b)=>a-b).map(w=>
  '<label><input type="checkbox" value="'+w+'" '+(enabled.has(w)?'checked':'')+'>'+fmt(w,4)+' мкм</label>').join('');
 $('poleReference').textContent='';
}
async function loadPole(){
 const generation=++poleGeneration;
 if($('poleMethod').value==='ScIce'&&!poleReferenceKeys.includes($('poleElement').value)){
  $('poleElement').value='M11';$('poleScale').value='log';
 }
 const query={shape:$('poleShape').value,wave:$('poleWave').value,method:$('poleMethod').value,element:$('poleElement').value};
 resetSizeErrors();$('poleHeat').hidden=true;$('poleLink').hidden=true;poleDataset=null;poleRows=[];poleSelection=[];poleErrors=[];enablePoleExport();
 $('poleDownload').disabled=$('poleGridDownload').disabled=true;setPoleExportsDisabled(true);
 $('polePlot').hidden=true;$('poleFormula').hidden=true;
 if($('polePlot').data){Plotly.purge('polePlot');$('polePlot').sizeZoomListener=false;$('polePlot').pointListener=false}
 poleControls(query);
 if(!query.wave){$('poleStatus').textContent='Нет доступных матриц.';return}
 $('poleStatus').textContent='Загружаю данные…';
 try{
  if(query.method!=='ScIce'){
   const methods=query.method==='compare'?[...$('poleCompareMethods').querySelectorAll('input:not(:disabled)')].map(b=>b.value):[query.method];
   const replies=await Promise.all(methods.map(method=>api('size-series?'+new URLSearchParams({...query,method}))
    .catch(e=>({rows:[],unreadable:[method],issue:method+' · '+e.message}))));
   if(generation!==poleGeneration)return;
   poleRows=replies.flatMap(r=>r.rows);poleErrors=replies.flatMap(r=>r.unreadable);
   query.issues=replies.filter(r=>r.issue).map(r=>r.issue);
  }
  poleDataset=query;
  await renderPole();
 }catch(error){
  if(generation===poleGeneration)$('poleStatus').textContent='Не удалось построить график. '+error.message;
 }
}
function poleRef(shape,wave){
 const key=shape+'/'+wave;
 if(!poleReferenceCache.has(key)){
  const request=api('size-series?'+new URLSearchParams({method:'ScIce',shape,wave}))
   .then(data=>data.reference).catch(error=>{poleReferenceCache.delete(key);throw error});
  poleReferenceCache.set(key,request);
 }
 return poleReferenceCache.get(key);
}

// Sample the selected matrix element and M11 on the same pair of angular nodes.
function poleSample(curve,field,theta,interpolate){
 const x=curve.theta;
 if(!curve[field]||!x.length)return null;
 let lo=0,hi=x.length;
 while(lo<hi){
  const mid=(lo+hi)>>1;
  if(x[mid]<theta)lo=mid+1;else hi=mid;
 }
 let a=lo-1,b=lo;
 if(Math.abs(x[b]-theta)<=1e-9)a=b;
 else if(Math.abs(x[a]-theta)<=1e-9)b=a;
 else if(!interpolate||a<0||b>=x.length)return null;
 const t=a===b?0:(theta-x[a])/(x[b]-x[a]);
 function at(y){
  if(!Number.isFinite(y[a])||!Number.isFinite(y[b]))return null;
  return a===b?y[a]:y[a]+t*(y[b]-y[a]);
 }
 const m11=at(curve.M11),raw=at(curve[field]);
 if(raw==null||m11==null)return null;
 return {raw,m11,left:x[a],right:x[b],sampling:a===b?'node':'linear'};
}
function poleDirection(){
 const {element,method}=poleDataset;
 const angular=poleKeys.includes(element),alone=method==='ScIce';
 const step=$('poleStep').valueAsNumber,n=Math.round(180/step);
 const theta=angular&&!alone?$('poleTheta').valueAsNumber:angular||element==='LDR'||element==='LR'?180:null;
 if(angular&&!alone){
  if(!(theta>=0&&theta<=180))throw Error('Задайте угол от 0 до 180°.');
  if(!(step>=0.001&&step<=180&&Math.abs(n*step-180)<1e-8))throw Error('Шаг от 0,001 до 180° должен делить 180° без остатка.');
  $('poleRange').max=n;$('poleRange').value=Math.round(theta/step);
  $('poleRange').setAttribute('aria-valuetext',fmt(Number($('poleRange').value)*step,7)+'°');
 }
 const norm=angular&&$('poleNorm').value==='ratio';
 const label=angular?element+(norm?' / M11':'')+' · '+theta+'°'+(norm?'':', мкм²/ср'):poleProps[element];
 return {element,theta,angular,step,n,norm,label,interpolate:$('poleInterpolate').checked};
}
function poleValue(r,d){
 const {element,theta,norm,angular,interpolate}=d;
 let sample,value;
 if(r.method==='ScIce'){
  if(angular&&theta!==180)return null;
  const raw=angular?r.values[element]:element==='LDR'?r.published_ldr:r.integrals[element];
  sample={raw,m11:r.values.M11,sampling:'ScIce'};
 }else if(angular||element==='LDR'){
  sample=poleSample(r.curve,angular?element:'M22',theta,interpolate);
  if(!sample)return null;
  if(element==='LDR')value=(sample.m11-sample.raw)/(sample.m11+sample.raw);
 }else{
  sample={raw:r.integrals[element],sampling:['g','g2','integral_M11','transport'].includes(element)?'quadrature':element==='LR'?'Cext/M11(180)':'archive'};
 }
 if(!Number.isFinite(sample.raw))return null;
 if(value===undefined)value=norm?sample.raw/sample.m11:sample.raw;
 return Number.isFinite(value)?{...sample,value}:null;
}
function poleX(r){
 const axis=$('poleMetric').value;
 if(axis==='native')return r.size;
 if(r.size_estimated&&!$('poleEstimate').checked)return null;
 return axis==='xeq'?r.xeq:axis==='radius'?r.r_eq_um:r.dmax_um;
}
function poleXTitle(){
 const axis=$('poleMetric').value;
 if(axis==='xeq')return 'ka_eq = 2πr_eq / λ';
 if(axis==='radius')return 'Объёмно-эквивалентный радиус r_eq, мкм';
 if(axis==='dmax')return 'Dmax, мкм';
 return (sizeDefinitions[poleDataset.shape]||'Размер частицы')+', мкм';
}
function poleSampleLabel(r){
 if(r.sampling==='linear')return 'Интерполяция между '+fmt(r.left,7)+'° и '+fmt(r.right,7)+'°';
 if(r.sampling==='node'){
  if(r.method==='GO')return 'Среднее по угловому бину GO';
  if(r.left===180&&r.value_source==='direct')return 'Прямой расчёт';
  if(r.left===180&&r.value_source==='interpolated')return 'Интерполяция решателя';
  return 'Узел сохранённой матрицы';
 }
 return ({ScIce:'Таблица ScIce-2025',quadrature:'Интегрирование по исходной сетке',archive:'Значение из расчёта'})[r.sampling]||r.sampling;
}
function poleAsPoints(r){
 return $('polePoints').checked&&!$('poleSeriesTable').hidden&&r.method==='PO'&&r.value_source==='direct';
}
function poleSeriesName(r){
 return [r.method,fmt(r.wave,5)+' мкм',r.method==='PO'?modeName(r.mode):'',r.method==='PO'?states[r.state]||r.state:'',
    r.method==='PO'?r.series_label:'',poleAsPoints(r)?'Прямой расчёт':''].filter(Boolean).join(' · ');
}
function poleTraces(rows,d){
 const groups=new Map(),traces=[];
 for(const r of rows){
  const key=poleSeriesName(r);
  if(!groups.has(key))groups.set(key,[]);
  groups.get(key).push(r);
 }
 for(const [name,points] of groups){
  points.sort((a,b)=>a.x-b.x);
  const first=points[0],scice=first.method==='ScIce';
  const color=scice?({'0.355':'#2876bc','0.532':'#b64419','1.064':'#b22a78'}[first.wave]||'#b64419'):
   ({GO:'#097867',ADDA:'#2c56b7',IITM:'#ac367e'}[first.method]||seriesColor(traces.length));
  const line=[],extra=[];
  for(let i=0;i<points.length;){
   let j=i+1;while(j<points.length&&points[j].x===points[i].x)j++;
   const block=points.slice(i,j);
   if(block.every(r=>r.value===block[0].value))line.push(block[0]);
   else{line.push(null);extra.push(...block)}
   i=j;
  }
  function add(series,mode,legend){
   if(!series.some(Boolean))return;
   traces.push({x:series.map(r=>r?.x??null),y:series.map(r=>r?.value??null),
    name,meta:{legendLabel:name},legendgroup:name,showlegend:legend,mode,connectgaps:false,
    line:{width:scice?2:2.4,color,dash:scice?'dash':'solid'},marker:{color,size:7,symbol:scice?'diamond':'circle'},
    customdata:series.map(r=>r?[poleSampleLabel(r),r.size_label+(r.diameter_um!=null?' · D '+fmt(r.diameter_um,5)+' мкм':''),
      r.source,r.m_real!=null?'n = '+r.m_real+' · k = '+r.m_imag:'',
      $('poleMetric').value==='native'?'':r.size_basis||'',[r.error_percent==null?'':'Оценка расчёта '+fmt(r.error_percent,4)+'%',r.fixed_dpl?'DPL '+r.fixed_dpl:'',r.N?'N '+r.N:''].filter(Boolean).join(' · '),r.id]:[]),
    hovertemplate:'%{customdata[1]}<br>x = %{x:.7g} · '+d.element+(d.norm?' / M11':'')+' = %{y:.8g}<br>%{customdata[0]}<br>%{customdata[2]}<br>%{customdata[3]}<br>%{customdata[4]}<br>%{customdata[5]}<extra>%{fullData.name}</extra>'});
  }
  if(poleAsPoints(first)){add(points,'markers',true);continue}
  add(line,scice&&line.length>2?'lines':'lines+markers',true);
  add(extra,'markers',!line.some(Boolean));
 }
 return traces;
}
function poleHints(d,available,compatible){
 const hints={g2:'g₂ = ⟨(3 cos²θ − 1) / 2⟩ с весом M11 по полной сфере.',albedo:'ω₀ = Csca / Cext по сохранённым сечениям.',transport:'Транспортное сечение Cext − g Csca по сохранённым сечениям и g из полной угловой матрицы.',LDR:'LDR = (M11 − M22) / (M11 + M22) при 180°. Для ScIce используется опубликованное DR.',
  LR:'LR = Cext / M11(180°). Для ScIce используется опубликованное LR.',
  g:'g = ∫ M11 cos θ dΩ / ∫ M11 dΩ. Оценка только по полным матрицам 0–180°.',
  integral_M11:'Оценка на исходной сетке 0–180°. Для GO используются телесные углы бинов, для остальных матриц — метод трапеций по cos θ.'};
 const notes=[];
 if(d.angular&&poleDataset.method!=='ScIce'){
  if(!d.interpolate)notes.push('Только узлы исходной сетки.');
  if(d.norm)notes.push('Отношение вычисляется после выбора значений Mij и M11 в заданном направлении.');
  if(poleGridRows.some(r=>r.method==='GO'))notes.push('GO содержит средние по угловым бинам.');
 }else if(!d.angular)notes.push(hints[d.element]||'Показаны только сохранённые значения. Пропуски не заменяются нулём.');
 if(poleDataset.method==='ScIce')notes.push('ScIce-2025 публикует M11 и M22 только при 180°, а также LDR, LR, Cext, Qext и площадь проекции.');
 $('poleFormula').textContent=notes.join(' ');$('poleFormula').hidden=!notes.length;
 $('poleReference').textContent=poleDataset.method==='ScIce'?'':!available?'В ScIce нет данных для этой формы.':
   !compatible?'В ScIce доступны M11 и M22 только при 180°, а также LDR, LR, Cext, Qext и площадь проекции.':
   poleDataset.method==='ADDA'?'Размер ScIce пересчитан по опубликованному xeq и длине волны каждой линии.':
   poleDataset.shape==='column'?'Для сравнения столбиков при одинаковой длине L учитывайте также диаметр D.':'';
}
async function renderPole(){
 const dataset=poleDataset,render=++poleRender;
 if(!dataset)return;
 const {method,shape,wave,element}=dataset,alone=method==='ScIce';
 resetSizeErrors();$('poleLink').hidden=true;$('poleHeat').hidden=true;poleSelection=[];poleGridRows=[];enablePoleExport();setPoleExportsDisabled(true);
 $('poleDownload').disabled=$('poleGridDownload').disabled=true;
 let d;
 try{d=poleDirection()}catch(e){$('polePlot').hidden=true;$('poleStatus').textContent=e.message;return}
 $('poleSeriesTable').hidden=!poleRows.some(r=>r.method==='PO')||d.theta!==180;
 $('polePoints').parentElement.hidden=$('poleSeriesTable').hidden;
 const state=$('poleState').value;
 const enabled=new Set([...$('poleCompareMethods').querySelectorAll('input:checked')].map(b=>b.value));
 const datasets=poleRows.filter(r=>(method!=='compare'||enabled.has(r.method))&&(r.method!=='PO'||!state||
  (state==='published')===['final','reference','archived','converged'].includes(r.state)));
 const models=datasets.filter(r=>r.size_estimated);
 $('poleModel').hidden=!models.length||$('poleMetric').value==='native';
 $('poleModelText').textContent=models.length?models.length+' шт. · '+models[0].size_basis:'';
 const eligible=datasets.filter(r=>Number.isFinite(poleX(r))&&poleX(r)>0);
 renderSizeList('pole',eligible.map(r=>({...r,size:poleX(r)})));
 const selected=eligible.filter(r=>sizeChecked('pole',poleX(r)));
 poleGridRows=selected.filter(r=>r.curve?.[element]);
 setupSizeHeat();
 $('poleGridDownload').disabled=!poleGridRows.length;
 $('poleGridDownload').title='Сетка 0–180° для выбранных расчётов. Пропуски отмечены как missing. ScIce доступна в таблице графика.';
 const compatible=poleReferenceKeys.includes(element)&&(!d.angular||d.theta===180);
 const boxes=[...$('poleRefs').querySelectorAll('input')];
 for(const box of boxes)box.disabled=!compatible;
 $('poleFull').disabled=!compatible||!boxes.some(b=>b.checked);
 poleHints(d,boxes.length,compatible);
 const waves=alone?[Number(wave)]:boxes.filter(b=>b.checked&&!b.disabled).map(b=>Number(b.value));
 const local=[];
 for(const r of selected){
  const p=poleValue(r,d);
  if(p)local.push({...r,...p,x:poleX(r)});
 }
 const refs=[],failures=[];
 if(compatible&&waves.length&&(alone||selected.length||method==='compare'&&!enabled.size)){
  $('poleStatus').textContent='Загружаю линии ScIce…';
  const data=await Promise.all(waves.map(w=>poleRef(shape,w).catch(()=>{failures.push(w);return []})));
  if(dataset!==poleDataset||render!==poleRender)return;
  const sizes=(local.length?local:selected).map(poleX),lo=Math.min(...sizes),hi=Math.max(...sizes);
  for(const series of data){
   let left=null,right=null;
   const clipped=!alone&&sizes.length>0&&!$('poleFull').checked;
   for(const r of series){
    const x=poleX(r),p=poleValue(r,d);
    if(!p||!Number.isFinite(x))continue;
    const point={...r,...p,x};
    if(clipped&&x<lo){if(!left||x>left.x)left=point}
    else if(clipped&&x>hi){if(!right||x<right.x)right=point}
    else refs.push(point);
   }
   if(clipped&&left&&series.some(r=>poleX(r)>=lo))refs.push(left);
   if(clipped&&right&&series.some(r=>poleX(r)<=hi))refs.push(right);
  }
 }
 const rows=[...local,...refs];
 const status=[...(dataset.issues||[])];
 if($('poleMetric').value!=='native'&&selected.some(r=>r.size_estimated))status.push('Использованы оценочные диаметры');
 if($('poleMetric').value==='dmax'&&shape==='droxtal')status.push('В ScIce Dmax равен диаметру описанной сферы');
 if($('poleMetric').value!=='native'&&shape.startsWith('arb'))status.push('Пересчёт по V/Dmax³ соответствующей формы ScIce');
 if(datasets.length>eligible.length)status.push('без размера по X — '+(datasets.length-eligible.length));
 if(!alone&&selected.some(r=>r.method==='IITM')&&element==='LDR'){
  status.push('IITM без подтверждения сходимости LDR — '+selected.filter(r=>r.method==='IITM'&&!r.ldr_converged).length);
 }
 if(shape==='bullet_rosette'&&selected.some(r=>r.method==='PO')&&selected.some(r=>['ADDA','IITM'].includes(r.method))){
  status.push('У PO пропорции ветвей зависят от размера, у ADDA и IITM форма фиксирована.');
 }
 if(['column','bullet','plate'].includes(shape)&&selected.some(r=>r.method==='ADDA'))status.push('У ADDA пропорции фиксированы. Проверьте соответствие геометрии других серий.');
 if(method==='compare'){
  const absent=[...enabled].filter(m=>!local.some(r=>r.method===m));
  if(absent.length)status.push('без точек — '+absent.join(', '));
 }
 if(!alone){
  status.push('Расчётов на графике — '+local.length+' из '+selected.length);
  if(d.angular){
   const linear=local.filter(r=>r.sampling==='linear').length;
   status.push('в узлах — '+(local.length-linear),'интерполировано — '+linear);
  }
  if(selected.length>local.length)status.push('без значения — '+(selected.length-local.length));
 }
 if(waves.length)status.push('точек ScIce — '+refs.length);
 if(!local.length&&selected.length&&d.angular){
  const spans=new Set(poleGridRows.map(r=>fmt(r.curve.theta[0],4)+'–'+fmt(r.curve.theta.at(-1),4)+'°'));
  if(!spans.size)status.push('Этот элемент отсутствует в выбранных матрицах.');
  else if(spans.size<=6)status.push('Диапазоны матриц — '+[...spans].join(', '));
 }
 if(!local.length&&selected.length&&!d.angular)status.push('В выбранных расчётах нет данных для '+element+'.');
 if(failures.length)status.push('Не удалось прочитать ScIce для λ '+failures.join(', '));
 if(poleErrors.length)status.push('ошибок чтения — '+poleErrors.length);
 if(!rows.length)status.push('Нет данных для выбранных условий.');
 const nonpositive=rows.filter(r=>r.value<=0).length;
 if(nonpositive&&$('poleScale').value==='log')status.push('На логарифмической оси Y скрыто значений ≤ 0 — '+nonpositive);
 $('poleStatus').textContent=status.join(' · ');
 poleSelection=rows;enablePoleExport();$('poleDownload').disabled=!rows.length;
 $('polePlot').hidden=!rows.length;
 if(!rows.length)return;
 await loadPlot();
 if(dataset!==poleDataset||render!==poleRender)return;
 const traces=poleTraces(rows,d);
 const layout=axes(d.label,$('poleScale').value,true);
 layout.xaxis.type=$('poleXScale').value;layout.xaxis.title.text=poleXTitle();
 layout.yaxis.automargin=true;layout.xaxis.automargin=true;
 dataset.title=$('poleShape').selectedOptions[0].textContent+' · '+d.label+' · '+(method==='compare'?[...enabled].join(' + '):method)+' · λ '+wave+' мкм';
 await Plotly.react('polePlot',traces,layout,{responsive:true,displaylogo:false});
 if(dataset!==poleDataset||render!==poleRender)return;
 $('polePlot').dataset.title=dataset.title;
 $('polePlot').dataset.sizeScope='size_'+method+(d.angular?'_'+d.theta+'deg':'');
 setPoleExportsDisabled(!traces.length);
 bindSizePoint();
 await setSizeGroups(rows,traces);
}
function poleSave(parts,name){
 const url=URL.createObjectURL(new Blob(parts,{type:'text/tab-separated-values;charset=utf-8'}));
 const a=document.createElement('a');a.href=url;
 a.download=['size',poleDataset.method,poleDataset.shape,'lambda'+poleDataset.wave,poleDataset.element,name].join('_')+'.tsv';
 a.click();setTimeout(()=>URL.revokeObjectURL(url),60000);
}
function poleTSV(row){
 return row.map(v=>String(v??'').replace(/[\r\n\t]/g,' ')).join('\t')+'\n';
}
$('poleDownload').onclick=guarded(()=>{
 const d=poleDirection();
 const fields=['id','method','shape','size','size_label','xeq','r_eq_um','dmax_um','size_basis','size_estimated','model_diameter_um','ldr_converged','diameter_um','wave','mode','state','round','error_percent','source','source_row','current_series','series_label','matrix_path','sha256','m_real','m_imag'];
 const lines=[poleTSV(['x', 'x_axis', 'theta_deg',d.element+(d.norm?'_over_M11':''),'sampling','left_deg','right_deg','source_at_180','M11',d.element==='LDR'?'M22':'raw',...fields])];
 for(const r of [...poleSelection].sort((a,b)=>a.x-b.x)){
  lines.push(poleTSV([r.x,poleXTitle(),d.theta,r.value,r.sampling,r.left,r.right,d.theta===180?r.value_source:null,r.m11,
   d.element==='LDR'&&r.method==='ScIce'?r.values.M22:r.raw,...fields.map(k=>r[k])]));
 }
 poleSave(lines,d.angular?d.theta+'deg':'values');
});
$('poleGridDownload').onclick=guarded(()=>{
 const d=poleDirection();
 if((d.n+1)*poleGridRows.length>1500000)throw Error('Для этой таблицы выберите меньше размеров или увеличьте шаг сетки.');
 const parts=[poleTSV(['method','shape','wave_um','size_um','xeq','dmax_um','r_eq_um','size_estimated','theta_deg',d.element+(d.norm?'_over_M11':''),'sampling','left_deg','right_deg','M11','raw','id'])];
 for(const r of poleGridRows){
  const lines=[];
  for(let i=0;i<=d.n;i++){
   const theta=Number((180*i/d.n).toFixed(10));
   const p=poleValue(r,{...d,theta});
   lines.push(poleTSV([r.method,r.shape,r.wave,r.size,r.xeq,r.dmax_um,r.r_eq_um,r.size_estimated,theta,p?.value,p?.sampling||'missing',p?.left,p?.right,p?.m11,p?.raw,r.id]));
  }
  parts.push(lines.join(''));
 }
 poleSave(parts,'grid_'+d.step+'deg');
});
enableSizeBrush('pole',renderPole);
$('poleSizes').onchange=guarded(async()=>{storeSizeSelection('pole');await renderPole()});
for(const [id,checked] of [['poleAllSizes',true],['poleNoSizes',false]]){
 $(id).onclick=guarded(async()=>{selectAllSizes('pole',checked);await renderPole()});
}
$('poleMethod').onchange=guarded(poleShapes);
$('poleShape').onchange=guarded(poleWaves);$('poleWave').onchange=guarded(loadPole);
$('poleElement').onchange=guarded(async()=>{
 $('poleScale').value=['M11','Cext','Csca','projected_area','integral_M11'].includes($('poleElement').value)?'log':'linear';
 await loadPole();
});
$('poleRefs').onchange=guarded(async()=>{
 const key=$('poleShape').value+'/'+$('poleWave').value;
 poleWavesEnabled.set(key,new Set([...$('poleRefs').querySelectorAll('input:checked')].map(b=>Number(b.value))));
 await renderPole();
});
$('poleBack').onclick=guarded(async()=>{$('poleTheta').value=180;await renderPole()});
$('poleRange').oninput=guarded(async()=>{
 $('poleTheta').value=Number((180*Number($('poleRange').value)/Number($('poleRange').max)).toFixed(10));
 await renderPole();
});
for(const id of ['poleXScale','poleScale','poleNorm','poleState','poleFull','polePoints','poleTheta','poleStep','poleInterpolate','poleMetric','poleEstimate','poleCompareMethods']){
 $(id).onchange=guarded(renderPole);
}
