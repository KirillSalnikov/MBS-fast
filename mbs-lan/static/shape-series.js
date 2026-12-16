'use strict';

let shapeTimer, shapeVersion=0, shapeRows=[];
const dimensionDraftKey=()=> 'mbs-geometry-v2/'+$('shape').value;
const shapeColumns=()=>[...$('shapeFields').querySelectorAll('[data-dimension]')];
function dimensionControl(field){
 const primary=field.key==='size_um',id=primary?'sizes':'geo-'+field.key;
 const title=esc(field.label),key=esc(field.key);
 const modes=option('list','Список')+option('range','Диапазон');
 const range=['min','max','step'].map((k,i)=>'<label>'+['От','До','Шаг'][i]+
  '<input type="text" inputmode="decimal" id="'+(primary?'s'+k:id+'-'+k)+'" data-bound="'+k+'" disabled></label>').join('');
 const placeholder=primary?'Например, 10 20 30':field.default==null?'Авто':String(field.default);
 return '<div class="dimension" data-dimension="'+key+'">'+
  '<div class="dimensionHeading"><label for="'+id+'" '+(primary?'id="sizeLabel"':'')+'>'+title+'</label>'+
  '<select aria-label="Способ ввода · '+title+'" id="'+(primary?'sizeMode':id+'-mode')+'">'+modes+'</select></div>'+
  '<div '+(primary?'id="listSizes"':'')+' data-list><input id="'+id+'" type="text" autocomplete="off" spellcheck="false" placeholder="'+placeholder+'" value="'+esc(primary?'':field.default??'')+'"></div>'+
  '<div '+(primary?'id="rangeSizes"':'')+' class="three" data-range hidden>'+range+'</div>'+
  '<small>'+esc(field.help)+'</small></div>';
}
function changeDimensionMode(col){
 const range=col.querySelector('select').value==='range';
 col.querySelector('[data-list]').hidden=range;
 col.querySelector('[data-range]').hidden=!range;
 const list=col.querySelector('[data-list] input');
 list.disabled=range;
 list.required=!range&&col.dataset.dimension==='size_um';
 for(const el of col.querySelectorAll('[data-bound]')){
  el.disabled=!range;el.required=range;
 }
}
function dimensionBody(){
 const dimensions={};
 for(const col of shapeColumns()){
  const key=col.dataset.dimension;
  dimensions[key]=col.querySelector('select').value==='range'
    ?Object.fromEntries([...col.querySelectorAll('[data-bound]')].map(e=>[e.dataset.bound,e.value]))
    :col.querySelector('[data-list] input').value.trim();
 }
 return {dimensions,droxtal_scale:$('shape').value==='droxtal'&&$('droxtalUnit').value==='scale'};
}
function saveShapeDraft(){
 const fields=[...$('shapeFields').querySelectorAll('input,select'),$('droxtalUnit')];
 try{localStorage.setItem(dimensionDraftKey(),JSON.stringify(Object.fromEntries(fields.map(el=>[el.id,el.value]))))}catch{}
}
function shapeFields(){
 const shape=schema.shapes.find(s=>s.value===$('shape').value);
 $('fileForm').hidden=shape.value!=='uploaded';
 $('shapehelp').textContent=shape.help;
 const [b,g]=shape.symmetry;
 $('symmetryHint').textContent='Симметрия β × γ · '+b+' × '+g+'   /   β 0–'+180/b+'°, γ 0–'+360/g+'°';
 $('droxtalUnit').parentElement.hidden=shape.value!=='droxtal';
 $('droxtalUnit').value='dmax';
 $('shapeFields').innerHTML=shape.fields.map(dimensionControl).join('');
 try{
  const saved=JSON.parse(localStorage.getItem(dimensionDraftKey()))||JSON.parse(localStorage.getItem('mbs-launch-sizes-v1'));
  if(saved)for(const el of [...$('shapeFields').querySelectorAll('input,select'),$('droxtalUnit')]){
   if(typeof saved[el.id]==='string'&&(el.type!=='select-one'||[...el.options].some(o=>o.value===saved[el.id])))el.value=saved[el.id];
  }
 }catch{}
 for(const col of shapeColumns())changeDimensionMode(col);
 updateShapeSummary();
}
function updateShapeSummary(){
 const seq=++shapeVersion;
 clearTimeout(shapeTimer);clearGeometry();shapeRows=[];
 $('geomRow').innerHTML='';$('geomRow').parentElement.hidden=true;
 $('geomBtn').disabled=true;
 const status=$('shapeCount');
 status.classList.remove('err');
 if($('shape').value==='droxtal'){
  $('sizeLabel').textContent=$('droxtalUnit').value==='scale'?'Масштаб SCALE, мкм':'Максимальный размер Dmax, мкм';
 }
 const body={params:{shape:$('shape').value},...dimensionBody()};
 if(!body.dimensions.size_um){
  status.textContent='Укажите размер частицы.';return;
 }
 status.textContent='Проверяю наборы…';
 shapeTimer=setTimeout(async()=>{
  try{
   const rows=await api('geometry-series',body);
   if(seq!==shapeVersion)return;
   shapeRows=rows;
   status.textContent='Наборов для расчёта — '+rows.length;
   $('geomBtn').disabled=false;
   $('geomRow').innerHTML=rows.map((r,i)=>option(i,'№'+(i+1)+' · '+r.geometry_label)).join('');
   $('geomRow').parentElement.hidden=rows.length<2;
   $('geomText').textContent=rows[0].geometry_label;
  }catch(e){
   if(seq!==shapeVersion)return;
   status.textContent=e.message;status.classList.add('err');
  }
 },140);
}
function shapeEdited(event){
 if(event.target.matches('select')&&event.target.closest('[data-dimension]'))changeDimensionMode(event.target.closest('[data-dimension]'));
 saveShapeDraft();updateShapeSummary();
}
function rewriteShapeRows(rows){
 $('droxtalUnit').value='dmax';
 for(const col of shapeColumns()){
  const key=col.dataset.dimension;
  const values=rows.map(r=>r.dimensions[key]);
  col.querySelector('select').value='list';
  col.querySelector('[data-list] input').value=(new Set(values).size===1&&key!=='size_um'?values.slice(0,1):values).join(' ');
  changeDimensionMode(col);
 }
 saveShapeDraft();updateShapeSummary();
}
$('shapeFields').addEventListener('input',shapeEdited);
$('droxtalUnit').addEventListener('input',shapeEdited);
$('geomRow').onchange=()=>{
 clearGeometry();
 $('geomText').textContent=shapeRows[$('geomRow').value]?.geometry_label||'';
};
$('geomRow').addEventListener('input',e=>e.stopPropagation());
