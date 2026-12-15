'use strict';
let poleCatalog=[], poleRows=[], poleSelection=[], poleErrors=[], poleGeneration=0;
let poleDataset=null, poleRender=0;
function setPoleExportsDisabled(disabled) {
 for (const button of document.querySelectorAll('[data-grapher-export="pole"]')) {
  button.disabled=disabled || button.dataset.busy==='1';
 }
}
const poleKeys=Array.from({length:16},(_,i)=>'M'+(1+Math.floor(i/4))+(1+i%4));
$('poleElement').innerHTML=poleKeys.map(k=>option(k,k)).join('')+option('LDR','LDR · деполяризация');

function poleOptions(id,values,label,preferred) {
 const el=$(id),prior=el.value;
 el.innerHTML=[...new Set(values)].sort(compareOptions).map(v=>option(v,label(v))).join('');
 for(const value of [prior,preferred])if([...el.options].some(o=>o.value===String(value))){el.value=value;break}
}
async function openPole(){
 const [matrices,reference]=await Promise.all([api('matrices'),api('backscatter/catalog')]);
 poleCatalog=[...matrices.filter(r=>(r.method||'PO')==='PO'&&r.theta_max===180),...reference];
 poleOptions('poleShape',poleCatalog.map(r=>r.shape),v=>poleCatalog.find(r=>r.shape===v).shape_label||shapes[v]||v,'column');
 await poleWaves();
}
async function poleWaves(){
 poleOptions('poleWave',poleCatalog.filter(r=>r.shape===$('poleShape').value).map(r=>r.wave),v=>fmt(v,5),'0.532');
 await loadPole();
}
async function loadPole(){
 const generation=++poleGeneration;
 const query={shape:$('poleShape').value,wave:$('poleWave').value};
 poleDataset=null;poleRows=[];poleSelection=[];poleErrors=[];enablePoleExport();
 $('poleDownload').disabled=true;setPoleExportsDisabled(true);$('poleImageActions').hidden=true;
 $('polePlot').hidden=true;$('poleReference').textContent='';
 if($('polePlot').data)Plotly.purge('polePlot');
 $('poleStatus').textContent='Загружаю обратное рассеяние…';
 try{
  const result=await api('backscatter?'+new URLSearchParams(query));
  if(generation!==poleGeneration)return;
  poleDataset={...query,title:'Обратное рассеяние при 180° · '+$('poleShape').selectedOptions[0].textContent+' · λ '+query.wave+' мкм'};
  poleRows=result.rows;poleErrors=result.unreadable;await renderPole();
 }catch(error){
  if(generation!==poleGeneration)return;
  $('poleStatus').textContent='Не удалось построить график. '+error.message;
 }
}
function poleValue(r,el,norm){
 const m=r.values;
 if(el==='LDR'){
  if(r.method==='ScIce'&&Number.isFinite(r.published_ldr))return r.published_ldr;
  const sum=m.M11+m.M22;
  if(!Number.isFinite(m.M11)||!Number.isFinite(m.M22)||!Number.isFinite(sum)||sum===0)return null;
  const ldr=(m.M11-m.M22)/sum;
  return Number.isFinite(ldr)?ldr:null;
 }
 const value=m[el];
 if(!Number.isFinite(value)||norm&&!m.M11)return null;
 return norm?value/m.M11:value;
}
async function renderPole(){
 const dataset=poleDataset, render=++poleRender;
 if(!dataset)return;
 $('poleImageActions').hidden=true;setPoleExportsDisabled(true);
 const el=$('poleElement').value,state=$('poleState').value;
 const normControl=$('poleNorm');
 if(el==='LDR'&&!normControl.disabled){normControl.dataset.previous=normControl.value;normControl.value='ldr'}
 if(el!=='LDR'&&normControl.disabled)normControl.value=normControl.dataset.previous||'';
 normControl.disabled=el==='LDR';
 const norm=el!=='LDR'&&normControl.value==='ratio';
 $('poleFormula').hidden=el!=='LDR';
 const display=r=>poleValue(r,el,norm);
 const eligible=poleRows.filter(r=>{
  const complete=['final','reference','archived','converged'].includes(r.state);
  return (!$('poleMethod').value||r.method===$('poleMethod').value)&&(r.method==='ScIce'||!state||(state==='published')===complete)
 });
 renderSizeList('pole',eligible.filter(r=>r.method==='PO'));
 const candidates=eligible.filter(r=>r.method!=='PO'||sizeChecked('pole',r.size));
 const po=candidates.filter(r=>r.method==='PO');
 const sizes=po.map(r=>r.size),lo=Math.min(...sizes),hi=Math.max(...sizes);
 const available=candidates.filter(r=>display(r)!=null);
 const limited=!$('poleFull').checked&&po.length>0;
 const refSizes=available.filter(r=>r.method==='ScIce').map(r=>r.size);
 $('poleFull').disabled=!po.length||!refSizes.length;
 const directCount=available.filter(r=>r.method==='PO'&&r.current_series&&r.value_source==='direct').length;

 const rangeLow=Math.max(...refSizes.filter(s=>s<=lo));
 const rangeHigh=Math.min(...refSizes.filter(s=>s>=hi));
 const rows=available.filter(r=>r.method!=='ScIce'||!limited||
   (r.size>=(Number.isFinite(rangeLow)?rangeLow:lo)&&r.size<=(Number.isFinite(rangeHigh)?rangeHigh:hi)));
 const ref=poleRows.find(r=>r.method==='ScIce');
 const reason=!ref?($('poleShape').value==='bullet_rosette'?'В ScIce нет таблицы для буллит-розеты.':'В ScIce нет таблицы для этой формы и длины волны.'):
  !['M11','M22','LDR'].includes(el)?'В ScIce для этого элемента нет опубликованных значений.':
  'ScIce · '+ref.source+' · n = '+fmt(ref.m_real,5)+', k = '+ref.m_imag+
  (ref.shape==='arb'?' · геометрия Arbitrary1':'')+
  (ref.shape==='column'?' · при сравнении по L учитывайте также диаметр D':'');
 const indices=[...new Set(po.filter(r=>r.m_real!=null).map(r=>String(r.m_real)+(r.m_imag?' + '+r.m_imag+'i':'')))];
 $('poleReference').textContent=reason+(ref&&indices.length?' · показатель преломления PO: '+indices.join(', '):'');
 const asPoints=r=>$('polePoints').checked&&r.method==='PO'&&r.current_series&&r.value_source==='direct';
 poleSelection=rows;enablePoleExport();
 const groups=new Map();
 for(const r of rows){
  const key=[r.method,modeName(r.mode),r.method==='ScIce'?'180°':(states[r.state]||r.state),r.series_label||'',asPoints(r)?'Прямой расчёт':''].filter(Boolean).join(' · ');
  if(!groups.has(key))groups.set(key,[]);groups.get(key).push(r);
 }
 $('poleDownload').disabled=!rows.length;
 $('poleStatus').textContent=rows.length+' матриц · '+new Set(rows.map(r=>r.size)).size+' размеров · прямых расчётов текущей серии: '+directCount+(candidates.length>available.length?' · без значения для '+el+': '+(candidates.length-available.length):'')+(poleErrors.length?' · ошибки чтения: '+poleErrors.length:'');
 await loadPlot();
 if(dataset!==poleDataset||render!==poleRender)return;
 const traces=[];
 for(const [name,points] of groups){
  points.sort((a,b)=>a.size-b.size);
  const scice=points[0].method==='ScIce';
  const color=scice?'#a34620':palette[traces.length%palette.length];
  // Do not draw vertical segments between different matrices of the same size.
  const line=[], extra=[];
  for(let i=0;i<points.length;){
   let j=i+1;while(j<points.length&&points[j].size===points[i].size)j++;
   const block=points.slice(i,j);
   if(block.every(r=>display(r)===display(block[0])))line.push(block[0]);
   else{line.push(null);extra.push(...block)}
   i=j;
  }
  function add(series,mode,legend){
   if(!series.some(Boolean))return;
   traces.push({x:series.map(r=>r?.size??null),y:series.map(r=>r?display(r):null),
    name,meta:{legendLabel:scice?'ScIce':'PO'},legendgroup:name,showlegend:legend,mode,connectgaps:false,
    line:{width:2.4,color,dash:scice?'dash':'solid'},marker:{color,size:7,symbol:scice?'diamond':'circle'},
    customdata:series.map(r=>r?[r.sample,displaySize(r)+(r.diameter_um!=null?' · D '+fmt(r.diameter_um,2)+' мкм':''),r.series_label||r.source,r.matrix_path||r.source,r.values.M11,r.values.M22]:[]),
    hovertemplate:'%{customdata[1]}<br>%{customdata[0]}<br>'+el+(norm?' / M11':'')+' = %{y:.7g}<br>%{customdata[2]}<br>M11 = %{customdata[4]:.7g} · M22 = %{customdata[5]:.7g}<br>%{customdata[3]}<extra>%{fullData.name}</extra>'});
  }
  if(asPoints(points[0])){add(points,'markers',true);continue}
  add(line,line.some((r,i)=>r&&!line[i-1]&&!line[i+1])?'lines+markers':'lines',true);add(extra,'markers',!line.some(Boolean));
 }
 const layout=axes(el+(norm?' / M11':''),$('poleScale').value,true);
 layout.xaxis.type=$('poleXScale').value;
 layout.xaxis.title.text=({column:'Длина столбика L',bullet:'Длина шестигранной части L',plate:'Диаметр D',droxtal:'Dmax (в ScIce — диаметр описанной сферы)',arb:'Dmax'}[$('poleShape').value]||'Размер частицы')+', мкм';
 $('polePlot').hidden=false;
 await Plotly.react('polePlot',traces,layout,{responsive:true,displaylogo:false});
 if(dataset!==poleDataset||render!==poleRender)return;
 $('polePlot').dataset.title=dataset.title;
 $('poleImageActions').hidden=!traces.length;setPoleExportsDisabled(!traces.length);
}
enableSizeBrush('pole',renderPole);
$('poleSizes').onchange=guarded(async()=>{storeSizeSelection('pole');await renderPole()});
for(const [id,checked] of [['poleAllSizes',true],['poleNoSizes',false]]){
 $(id).onclick=guarded(async()=>{selectAllSizes('pole',checked);await renderPole()});
}
$('poleShape').onchange=guarded(poleWaves);$('poleWave').onchange=guarded(loadPole);
$('poleElement').onchange=guarded(async()=>{$('poleScale').value=elementScale($('poleElement').value);await renderPole()});
for(const id of ['poleXScale','poleScale','poleNorm','poleState','poleMethod','poleFull','polePoints'])$(id).onchange=guarded(renderPole);
$('poleDownload').onclick=()=>{
 const el=$('poleElement').value,ratio=el!=='LDR'&&$('poleNorm').value==='ratio';
 const fields=['id','method','shape','size','size_label','diameter_um','wave','mode','state','round','error_percent','sample','source','source_row','current_series','value_source','series_label','matrix_path','published_ldr','sha256','m_real','m_imag'];
 const lines=[[...fields,el+(ratio?'_over_M11':'_display'),...poleKeys].join('\t')];
 for(const r of [...poleSelection].sort((a,b)=>a.size-b.size)){
  lines.push([...fields.map(k=>r[k]),poleValue(r,el,ratio),...poleKeys.map(k=>r.values[k])].map(v=>String(v??'').replace(/[\r\n\t]/g,' ')).join('\t'))
 }
 const url=URL.createObjectURL(new Blob([lines.join('\n')+'\n'],{type:'text/tab-separated-values;charset=utf-8'}));
 const a=document.createElement('a');a.href=url;a.download='backscatter_'+poleDataset.shape+'_lambda'+poleDataset.wave+'_'+el+'.tsv';a.click();setTimeout(()=>URL.revokeObjectURL(url),60000);
};
