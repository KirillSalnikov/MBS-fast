'use strict';
const opticalMethods=['po','go','adda'];
const comparisonMethods=['po','go'];
let sharedShapeComparison=false;
const sizeChoices=new Map();
function sizeScope(key){return 'mbs-sizes-v1/'+key+'/'+$(key+'Shape').value+(key==='pole'?'/'+$('poleMethod').value:'')}
function sizeSelection(key){
 const scope=sizeScope(key);
 if(!sizeChoices.has(scope)){
  let saved;
  try{saved=JSON.parse(sessionStorage.getItem(scope))}catch{}
  const valid=typeof saved?.defaultChecked==='boolean'&&Array.isArray(saved.exceptions);
  sizeChoices.set(scope,valid?{defaultChecked:saved.defaultChecked,exceptions:new Set(saved.exceptions)}:{defaultChecked:true,exceptions:new Set()});
 }
 return sizeChoices.get(scope);
}
function saveSizeSelection(key){
 const {defaultChecked,exceptions}=sizeSelection(key);
 try{sessionStorage.setItem(sizeScope(key),JSON.stringify({defaultChecked,exceptions:[...exceptions]}))}catch{}
}
function sizeChecked(key,value){
 const selection=sizeSelection(key);
 return selection.defaultChecked!==selection.exceptions.has(String(value));
}
function selectAllSizes(key,checked){
 const selection=sizeSelection(key);
 selection.defaultChecked=checked;selection.exceptions.clear();saveSizeSelection(key);
}
function controlLabel(text,id){return '<label>'+text+'<select id="'+id+'"></select></label>'}
function storeSizeSelection(key){
 const sizes=[...$(key+'Sizes').querySelectorAll('input')];
 const selection=sizeSelection(key);
 for(const input of sizes){
  if(input.checked===selection.defaultChecked)selection.exceptions.delete(input.value);
  else selection.exceptions.add(input.value);
 }
 saveSizeSelection(key);
 sizeLabel(key);
}
function enableSizeBrush(key, onChange){
 const grid=$(key+'Sizes');
 let stroke=null,skipClick=false;
 function hit(node){
  const label=node?.closest('label');
  return label&&grid.contains(label)?label.querySelector('[data-size]'):null;
 }
 function move(e){
  if(!stroke||stroke.id!==e.pointerId)return;
  const dx=e.clientX-stroke.x,dy=e.clientY-stroke.y;
  if(!stroke.dragged&&Math.hypot(dx,dy)<4)return;
  stroke.dragged=true;stroke.first.checked=stroke.value;
  // Sample the path between mouse events so a fast sweep includes narrow cells.
  const steps=Math.max(1,Math.ceil(Math.max(Math.abs(dx),Math.abs(dy))/6));
  for(let step=1;step<=steps;step++){
   const node=document.elementFromPoint(stroke.x+dx*step/steps,stroke.y+dy*step/steps);
   const input=hit(node);if(input)input.checked=stroke.value;
  }
  stroke.x=e.clientX;stroke.y=e.clientY;sizeLabel(key);
 }
 grid.addEventListener('pointerdown',e=>{
  if(e.pointerType!=='mouse'||e.button!==0)return;
  const first=hit(e.target);if(!first)return;
  skipClick=false;
  stroke={id:e.pointerId,first,value:!first.checked,x:e.clientX,y:e.clientY,dragged:false};
  e.target.setPointerCapture(e.pointerId);
 });
 grid.addEventListener('pointermove',move);
 function finish(e){
  if(!stroke||stroke.id!==e.pointerId)return;
  if(e.type==='pointerup')move(e);
  const applied=stroke.dragged;stroke=null;
  if(applied){
   skipClick=true;storeSizeSelection(key);guarded(onChange)();
  }
 }
 for(const name of ['pointerup','pointercancel','lostpointercapture'])grid.addEventListener(name,finish);
 grid.addEventListener('click',e=>{
  if(skipClick&&e.detail>0){skipClick=false;e.preventDefault();e.stopPropagation();}
 },true);
}
for(const key of opticalMethods){
 const box=$(key+'Filters');
 box.innerHTML='<div class="opticsFields">'+controlLabel('Форма',key+'Shape')+controlLabel('λ, мкм',key+'Wave')+
  (key==='po'?controlLabel('Состояние','poState')+controlLabel('Режим','poMode'):'')+
  (key==='adda'?'<label>Версия расчётов<select id="addaSeries"><option value="latest">Последние угловые матрицы</option><option value="all">Все сохранённые версии</option></select></label><small>Размеры: ka_eq = 2πr_eq / λ. В выгрузке size_um — объёмно-эквивалентный радиус r_eq. Матрицы: мкм²/ср. Показаны угловые матрицы. Одиночные расчёты при 180° скрыты.</small><small id="addaSummary"></small>':'')+'</div>'+
  '<details class="methodSizes"><summary id="'+key+'SizeLabel">Размеры, мкм</summary><div class="actions">'+
  '<button type="button" class="secondary" data-sizes="all">Все размеры</button><button type="button" class="secondary" data-sizes="none">Снять выбор</button></div><small>Проведите мышью по размерам. Начните с отмеченного, чтобы снять выбор.</small><div class="sizeOptions" id="'+key+'Sizes"></div></details>';
 enableSizeBrush(key,()=>filterMatrices(true));
 box.addEventListener('change',guarded(async e=>{
  if(e.target.matches('select')){
   if(key!=='adda'&&sharedShapeComparison&&(e.target.id===key+'Wave'||e.target.id===key+'Shape'&&!commonSizesActive())){
    sharedShapeComparison=false;refreshMethod(key==='go'?'po':'go');
   }
   refreshMethod(key);
   if(key!=='adda'&&commonSizesActive()&&e.target.id===key+'Shape'){
    const other=key==='go'?'po':'go';
    $(other+'Shape').value=e.target.value;refreshMethod(other);
   }
   if(commonSizesActive())for(const k of opticalMethods)refreshSizes(k);
  }else if(e.target.matches('[data-size]')){
   storeSizeSelection(key);
  }else return;
  await filterMatrices(true);
 }));
 box.addEventListener('click',guarded(async e=>{
  const button=e.target.closest('[data-sizes]');if(!button)return;
  selectAllSizes(key,button.dataset.sizes==='all');
  refreshMethod(key);await filterMatrices(true);
 }));
 $(key+'Enabled').onchange=guarded(async()=>{
  box.hidden=!$(key+'Enabled').checked;
  if(key==='adda'&&!box.hidden&&(commonSizesActive()||sharedShapeComparison)){
   setCommonSizes(false);sharedShapeComparison=false;for(const k of comparisonMethods)refreshMethod(k);
  }
  if(box.hidden&&(commonSizesActive()||sharedShapeComparison)){setCommonSizes(false);sharedShapeComparison=false;for(const k of opticalMethods)refreshMethod(k);}
  showAngleControls();await filterMatrices(true);
 });
 box.hidden=!$(key+'Enabled').checked;
}
function methodRows(key){return catalog.filter(row=>row.method===key.toUpperCase())}
function stateGroup(state){return ['final','archived','converged'].includes(state)?'published':state}
function matchField(rows,id,field){
 if(id==='poState'&&$(id).value==='published')return rows.filter(r=>stateGroup(r.state)==='published');
 const value=$(id).value;return value?rows.filter(row=>String(row[field])===value):rows;
}
function commonShapes(){
 const po=new Set(methodRows('po').map(r=>r.shape));
 return [...new Set(methodRows('go').map(r=>r.shape).filter(shape=>po.has(shape)))];
}
function methodScope(key){
 const rows=methodRows(key);
 if(key==='adda'){
  const series=$('addaSeries').value;
  return series==='latest'?rows.filter(r=>r.adda_latest):series==='all'?rows:rows.filter(r=>r.adda_series===series);
 }
 if(!commonSizesActive()&&!sharedShapeComparison)return rows;
 const shared=new Set(commonShapes());
 return rows.filter(r=>shared.has(r.shape));
}
function methodOptions(key,initial){
 if(key==='adda'){
  const series=$('addaSeries'),prior=series.value||'latest';
  const all=methodRows(key),stamp=all[0]?.database_snapshot;
  $('addaSummary').textContent=all.length+' угловых матриц · '+new Set(all.map(r=>r.shape)).size+' форм · '+new Set(all.map(r=>r.wave)).size+' длин волн'+(stamp?' · срез '+new Date(stamp).toLocaleString('ru-RU'):'');
  const names=new Map(methodRows(key).map(r=>[r.adda_series,r.series_label]));
  series.innerHTML=option('latest','Последние угловые матрицы')+option('all','Все сохранённые версии')+[...names].map(([value,label])=>option(value,label)).join('');
  series.value=names.has(prior)||['latest','all'].includes(prior)?prior:'latest';
 }
 let rows=methodScope(key);
 fillFilter(key+'Shape',rows.map(r=>r.shape),v=>rows.find(r=>r.shape===v)?.shape_label||shapes[v]||v,'Все формы');
 if(initial)$(key+'Shape').value=initial.shape;
 rows=matchField(rows,key+'Shape','shape');
 fillFilter(key+'Wave',rows.map(r=>r.wave),v=>fmt(v,5),'Все длины волн');
 if(initial)$(key+'Wave').value=String(initial.wave);
 rows=matchField(rows,key+'Wave','wave');
 if(key==='po'){
  fillFilter('poState',['published',...rows.map(r=>stateGroup(r.state))],v=>v==='published'?'Итоговые и архивные':states[v]||v,'Все состояния');
  if(initial)$('poState').value=stateGroup(initial.state);
  rows=matchField(rows,'poState','state');
  fillFilter('poMode',rows.map(r=>r.mode),modeName,'Все режимы');
  if(initial)$('poMode').value=initial.mode;
  rows=matchField(rows,'poMode','mode');
 }
 return rows;
}
function sizeLabel(key){
 const inputs=$(key+'Sizes').querySelectorAll('input');
 $(key+'SizeLabel').textContent=(key==='adda'?'Размеры ka_eq · ':key==='pole'&&$('poleMethod').value==='ADDA'?'Размеры ka_eq · ':'Размеры, мкм · ')+[...inputs].filter(x=>x.checked).length+' из '+inputs.length;
}
function filteredMethodRows(key){
 let rows=matchField(matchField(methodScope(key),key+'Shape','shape'),key+'Wave','wave');
 if(key==='po')rows=matchField(matchField(rows,'poState','state'),'poMode','mode');
 return rows;
}
function refreshMethod(key,initial){
 methodOptions(key,initial);refreshSizes(key);
}
function refreshSizes(key){
 let rows=filteredMethodRows(key);
 if(key!=='adda'&&commonSizesActive()){
  const other=filteredMethodRows(key==='go'?'po':'go');
  const paired=commonPairs([...rows,...other],r=>r,()=>null);
  rows=rows.filter(r=>paired.has(r));
 }
 renderSizeList(key,rows);
}
function renderSizeList(key,rows){
 const sizes=[...new Set(rows.map(r=>r.size))].sort((a,b)=>a-b);
 const grid=$(key+'Sizes');
 // Keep the native inputs (focus, scrolling and pointer capture) during chart redraws.
 const inputs=grid.querySelectorAll('input');
 if(inputs.length!==sizes.length||sizes.some((v,i)=>inputs[i].value!==String(v))){
  grid.innerHTML=sizes.map(v=>{
   const row=rows.find(r=>r.size===v);
   const label=key==='pole'&&row.method==='ADDA'?fmt(row.xeq,5):key==='adda'?'ka '+fmt(row.xeq,3):v==null?'Без размера':fmt(v,2);
   return '<label title="'+esc(key==='adda'||key==='pole'?row.size_label:v==null?'Размер не указан':String(v)+' мкм')+'"><input type="checkbox" data-size value="'+esc(String(v))+'"><span>'+esc(label)+'</span></label>';
  }).join('');
 }
 for(const input of grid.querySelectorAll('input'))input.checked=sizeChecked(key,input.value);

 sizeLabel(key);
}
function refreshMethodFilters(first){
 const shared=commonShapes();
 fillFilter('compareShape',shared,v=>shapes[v]||catalog.find(r=>r.shape===v)?.shape_label||v,'Все общие формы');
 $('compareGO').disabled=!shared.length;
 for(const key of opticalMethods){
  const rows=methodRows(key);
  const initial=key==='po'?rows.find(r=>r.shape==='bullet'&&r.state==='final'&&r.wave===0.355):rows.find(r=>r.shape==='column'&&r.wave===0.532);
  const firstRow=(key==='adda'&&rows.find(r=>r.adda_latest&&r.shape==='bullet_rosette'&&r.wave===.355))||initial||(key==='po'&&rows.find(r=>stateGroup(r.state)==='published'))||rows[0];
  const defaults=key==='po'?{...firstRow,state:'published'}:firstRow;
  refreshMethod(key,first&&firstRow?defaults:null);
 }
 if(commonSizesActive())for(const k of opticalMethods)refreshSizes(k);
}
function commonSizesActive(){return $('commonSizes').getAttribute('aria-pressed')==='true'}
function setCommonSizes(on){$('commonSizes').setAttribute('aria-pressed',String(on))}
function nominalSize(r){return Number(Number(r.nominal_size??r.size).toPrecision(4))}
function commonPairs(items,rowOf,elementOf){
 // GO's archive labels the nominal sizes to four significant digits.
 const keys=new Map(),groups=new Map();
 for(const item of items){
  const r=rowOf(item);
  if(!r.shape||!(r.size>0))continue;
  const key=JSON.stringify([r.shape,nominalSize(r),elementOf(item)]);
  keys.set(item,key);
  const mask=(groups.get(key)||0)|(r.method==='GO'?2:1);
  groups.set(key,mask);
 }
 return new Set(items.filter(item=>groups.get(keys.get(item))===3));
}
$('commonSizes').onclick=guarded(async()=>{
 const on=!commonSizesActive();setCommonSizes(on);
 if(on){
  $('addaEnabled').checked=false;$('addaFilters').hidden=true;
  const poShapes=new Set(methodRows('po').map(r=>r.shape));
  const shared=methodRows('go').map(r=>r.shape).filter(shape=>poShapes.has(shape));
  const shape=$('poShape').value===$('goShape').value&&shared.includes($('poShape').value)?$('poShape').value:($('compareShape').value||'');
  for(const k of comparisonMethods){
   $(k+'Enabled').checked=true;$(k+'Filters').hidden=false;
   if($(k+'Shape').value!==shape){$(k+'Shape').value=shape;}
  }
 }
 for(const k of opticalMethods)refreshMethod(k);
 if(on)for(const k of opticalMethods)refreshSizes(k);
 showAngleControls();await filterMatrices(true);
});
function selectedMethodMatrices(){
 const rows=opticalMethods.filter(key=>$(key+'Enabled').checked).flatMap(key=>{
  return filteredMethodRows(key).filter(r=>sizeChecked(key,r.size));
 });
 const groups={};
 if(sharedShapeComparison)for(const key of comparisonMethods){
  groups[key]=new Set(filteredMethodRows(key).map(r=>r.shape+'|'+r.wave));
 }
 const common=sharedShapeComparison?rows.filter(r=>groups[r.method==='GO'?'po':'go'].has(r.shape+'|'+r.wave)):rows;
 return commonSizesActive()?[...commonPairs(common,r=>r,()=>null)]:common;
}
const anglePresets=[['0–180','Все углы · 0–180°'],['0–20','Вперёд · 0–20°'],['20–160','Средние углы · 20–160°'],['160–180','Назад · 160–180°'],['0–20; 160–180','Оба конуса · 0–20° и 160–180°'],['custom','Задать углы…']];
for(const [key,label] of [['common','Диапазон θ'],['po','Диапазон θ для PO'],['go','Диапазон θ для GO'],['adda','Диапазон θ для ADDA']]){
 $(key+'Angles').innerHTML='<label>'+label+'<select id="'+key+'Preset">'+anglePresets.map(([v,n])=>option(v,n)).join('')+
  '</select></label><label id="'+key+'CustomLabel" hidden>Угол или интервалы, °<input id="'+key+'Custom" value="0–20; 160–180" placeholder="5–25; 165–180"></label>';
 $(key+'Preset').onchange=guarded(async()=>{
  $(key+'CustomLabel').hidden=$(key+'Preset').value!=='custom';await drawMatrix();
 });
 $(key+'Custom').onchange=guarded(drawMatrix);
}
function showAngleControls(){
 const shared=$('angleMode').value==='shared';
 $('commonAngles').hidden=!shared;
 for(const k of opticalMethods)$(k+'Angles').hidden=shared||!$(k+'Enabled').checked;
}
$('angleMode').onchange=guarded(async()=>{showAngleControls();await drawMatrix()});
function mergeRanges(ranges){
 const result=[];
 for(const [lo,hi] of ranges.slice().sort((a,b)=>a[0]-b[0])){
  if(!result.length||lo>result[result.length-1][1])result.push([lo,hi]);
  else result[result.length-1][1]=Math.max(result[result.length-1][1],hi);
 }
 return result;
}
function readMatrixAngles(method){
 const k=$('angleMode').value==='shared'?'common':method.toLowerCase();
 const preset=$(k+'Preset').value;
 const parts=(preset==='custom'?$(k+'Custom').value:preset).replaceAll(',','.').split(';');
 const ranges=[];
 for(const part of parts){
  const match=part.trim().match(/^(\d+(?:\.\d+)?)(?:\s*[-–—]\s*(\d+(?:\.\d+)?))?$/);
  if(!match||parts.length>2)return null;
  const lo=Number(match[1]),hi=Number(match[2]??match[1]);
  if(hi<lo||hi>180)return null;
  ranges.push([lo,hi]);
 }
 return mergeRanges(ranges);
}
$('compareGO').onclick=guarded(async()=>{
 $('addaEnabled').checked=false;$('addaFilters').hidden=true;
 const shape=$('compareShape').value;
 sharedShapeComparison=true;
 const group=new Set(shape?[shape]:commonShapes());
 const go=methodRows('go').filter(r=>group.has(r.shape));
 const pairs=new Set(go.map(r=>r.shape+'|'+r.wave));
 const wavesByShape=[...group].map(s=>new Set(methodRows('po').filter(r=>r.shape===s&&pairs.has(s+'|'+r.wave)).map(r=>String(r.wave))));
 const wave=[$('poWave').value,$('goWave').value,'0.532',...(wavesByShape[0]||[])].find(v=>wavesByShape.every(set=>set.has(v)))||'';
 for(const k of comparisonMethods){
  $(k+'Enabled').checked=true;$(k+'Filters').hidden=false;
  $(k+'Shape').value=shape;
  refreshMethod(k);$(k+'Wave').value=wave;
  if(k==='po')$('poMode').value='';
  refreshMethod(k);
 }
 if(commonSizesActive())for(const k of opticalMethods)refreshSizes(k);
 showAngleControls();await filterMatrices();
});

const compactMatrixLayout=matchMedia('(max-width: 1120px)');
function placeMatrixFilters(){ $('matrixFiltersPanel').open=!compactMatrixLayout.matches; }
placeMatrixFilters();
compactMatrixLayout.addEventListener('change',placeMatrixFilters);
