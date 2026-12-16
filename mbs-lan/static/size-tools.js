'use strict';

function bindSizePoint(){
 const plot=$('polePlot');
 if(plot.pointListener)return;
 plot.pointListener=true;
 plot.on('plotly_click',event=>{
  const id=event.points[0]?.customdata?.[6];
  const r=poleSelection.find(x=>x.id===id);
  if(!r)return;
  const d=poleDirection();
  openInspect(r.method+' · '+d.label,r.size_label+' · λ '+r.wave+' мкм');
  const facts={'Значение':r.value,'Получено':poleSampleLabel(r),'Основа размера':r.size_basis,
   'ka_eq':r.xeq,'r_eq, мкм':r.r_eq_um,'Dmax, мкм':r.dmax_um,'D, мкм':r.diameter_um,
   'D модели, мкм':r.size_estimated?r.model_diameter_um:null,'n':r.m_real,'k':r.m_imag,
   'Число диполей':r.N,'DPL':r.fixed_dpl,'Критерий':r.precision_policy,
   'Оценка расчёта, %':r.error_percent,'Сходимость LDR':r.ldr_converged,
   'Источник':r.source,'Идентификатор':r.id,'SHA256':r.sha256};
  const link='/api/matrices/'+encodeURIComponent(r.id)+'/files/matrix?version='+encodeURIComponent(r.sha256||'');
  $('inspectBody').innerHTML=(r.method==='ScIce'?'':'<p><a href="'+esc(link)+'" download>Скачать матрицу</a></p>')+
   '<table>'+Object.entries(facts).filter(([,v])=>v!=null).map(([k,v])=>'<tr><th>'+esc(k)+'</th><td style="overflow-wrap:anywhere;white-space:normal">'+esc(v)+'</td></tr>').join('')+'</table>';
  if(r.method!=='ScIce'){
   const root=document.createElement('div');
   $('inspectBody').prepend(root);
   void launchUI.load([{row:r,label:'Команда запуска'}],root);
  }
 });
}

let heatSeries=new Map();
function setupSizeHeat(){
 const heat=$('poleHeat');
 heat.hidden=!poleGridRows.length;
 if(heat.hidden)return;
 heatSeries=new Map();
 for(const row of poleGridRows){
  const name=poleSeriesName(row);
  if(!heatSeries.has(name))heatSeries.set(name,[]);
  heatSeries.get(name).push(row);
 }
 const picker=$('poleHeatSeries'),prior=picker.value;
 picker.innerHTML=[...heatSeries.keys()].map(k=>option(k,k)).join('');
 if(heatSeries.has(prior))picker.value=prior;
 refreshHeatReference();
}
function refreshHeatReference(){
 const picker=$('poleHeatReference'),prev=picker.value;
 picker.innerHTML=option('','Значение параметра')+[...heatSeries.keys()].filter(k=>k!==$('poleHeatSeries').value)
  .map(k=>option(k,'Ошибка относительно '+k)).join('');
 if([...picker.options].some(o=>o.value===prev))picker.value=prev;
 if($('poleHeat').open)drawSizeHeat();
}
async function drawSizeHeat(){
 if($('poleHeat').hidden||!$('poleHeat').open||!poleDataset)return;
 const left=heatSeries.get($('poleHeatSeries').value)||[],right=heatSeries.get($('poleHeatReference').value)||[];
 const d=poleDirection(),plot=$('poleHeatPlot'),note=$('poleHeatNote');
 const sizes=[...new Set(left.map(poleX))].sort((a,b)=>a-b);
 const log=!right.length&&$('poleScale').value==='log';
 plot.hidden=true;
 if((d.n+1)*(left.length+right.length)>400000){
  note.textContent='Для карты выберите меньше размеров или увеличьте шаг сетки.';return;
 }
 const theta=[],z=[];
 let count=0;
 const read=r=>({x:poleX(r),value:poleValue(r,d)?.value??null,id:r.id});
 for(let i=0;i<=d.n;i++){
  d.theta=Number((180*i/d.n).toFixed(10));
  theta.push(d.theta);
  const ref=sizeNodes(right.map(read));
  const values=sizeNodes(left.map(read)).map(p=>{
   if(p.value==null)return null;
   let v=p.value;
   if(right.length){
    const sample=sizeReference(ref,p.x,sizeMatchMode());
    if(!sample?.value)return null;
    v=100*Math.abs((v-sample.value)/sample.value);
   }else if(log){
    if(v<=0)return null;
    v=Math.log10(v);
   }
   count++;return v;
  });
  z.push(values);
 }
 note.textContent=count?'Шаг '+fmt(d.step,5)+'°. Пустые ячейки соответствуют пропускам. Нажмите ячейку, чтобы выбрать направление.':'Нет общих значений на этой сетке.';
 if(!count)return;
 await loadPlot();
 const label=right.length?'|Δ|, %':(log?'log₁₀ ':'')+d.element+(d.norm?' / M11':'');
 const layout=axes('Угол θ, °','linear',false);
 layout.xaxis.title.text=poleXTitle();layout.xaxis.type=$('poleXScale').value;
 layout.yaxis.range=[0,180];layout.yaxis.dtick=30;layout.margin.r=75;
 const x=sizes.map(v=>layout.xaxis.type==='log'?Math.log10(v):v);
 // Plotly heatmap cell boundaries are computed in linear coordinates. Supply
 // explicit edges at geometric midpoints for a logarithmic size axis.
 const edges=x.map((v,i)=>i?(v+x[i-1])/2:v-((x[1]??v+0.1)-v)/2);
 edges.push(2*x.at(-1)-edges.at(-1));
 plot.hidden=false;
 await Plotly.react(plot,[{type:'heatmap',x:edges.map(v=>layout.xaxis.type==='log'?10**v:v),y:theta,z,
   colorscale:right.length?'YlOrRd':'Viridis',reversescale:!!right.length,hoverongaps:false,connectgaps:false,
   customdata:z.map(()=>sizes),
   colorbar:{title:{text:label},thickness:15},hovertemplate:'X = %{customdata:.7g}<br>θ = %{y}°<br>'+label+' = %{z:.6g}<extra></extra>'}],
   layout,{responsive:true,displaylogo:false});
 if(!plot.selectAngle){
  plot.selectAngle=true;
  plot.on('plotly_click',guarded(async e=>{
   $('poleTheta').value=e.points[0].y;await renderPole();$('polePlot').scrollIntoView({block:'center'});
  }));
 }
}
$('poleHeatSeries').onchange=refreshHeatReference;
$('poleHeatReference').onchange=guarded(drawSizeHeat);
$('poleHeat').ontoggle=guarded(drawSizeHeat);

const sizeLinkFields=['Method','Shape','Wave','State','Metric','Element','Norm','XScale','Scale','Theta','Step',
 'Interpolate','Full','Points','Estimate','Baseline','Match','ErrorKind','Tolerance','OtherWaves'];
$('poleShare').onclick=()=>{
 if(!poleDataset)return;
 const params=new URLSearchParams();
 for(const key of sizeLinkFields){
  const el=$('pole'+key);
  params.set(key,el.type==='checkbox'?Number(el.checked):el.value);
 }
 for(const key of ['Refs','CompareMethods'])params.set(key,[...$('pole'+key).querySelectorAll('input:checked')].map(b=>b.value).join(','));
 const inputs=[...$('poleSizes').querySelectorAll('input')];
 if(inputs.some(el=>!el.checked))params.set('Sizes',inputs.filter(el=>el.checked).map(el=>el.value).join(','));
 const url=new URL(location.href);url.hash='pole/'+params;
 const box=$('poleLink');box.value=url.href;box.hidden=false;box.select();
 navigator.clipboard?.writeText(box.value).catch(()=>{});
};
let lastSizeLink='';
async function restoreSizeLink(){
 const hash=location.hash;
 if(!hash.startsWith('#pole/')){lastSizeLink='';return false}
 if(hash===lastSizeLink)return false;
 lastSizeLink=hash;
 const params=new URLSearchParams(hash.slice(6));
 function set(key){
  const el=$('pole'+key),v=params.get(key);
  if(v==null)return;
  if(el.type==='checkbox')el.checked=v==='1';
  else if(el.type==='number'&&Number.isFinite(Number(v)))el.value=Number(v);
  else if([...el.options].some(o=>o.value===v&&!o.disabled))el.value=v;
 }
 set('Method');
 const rows=poleMethods();
 poleOptions('poleShape',rows.map(r=>r.shape),v=>rows.find(r=>r.shape===v).shape_label||shapes[v]||v,'droxtal');
 set('Shape');
 poleOptions('poleWave',rows.filter(r=>r.shape===$('poleShape').value).map(r=>r.wave),v=>fmt(v,5),'0.532');
 set('Wave');
 for(const el of $('poleElement').options)el.disabled=false;
 for(const key of sizeLinkFields)if(!['Method','Shape','Wave','Metric','Baseline'].includes(key))set(key);
 const query={shape:$('poleShape').value,wave:$('poleWave').value,method:$('poleMethod').value,element:$('poleElement').value};
 poleControls(query);set('Metric');
 for(const key of ['Refs','CompareMethods']){
  if(!params.has(key))continue;
  const values=params.get(key).split(',');
  for(const el of $('pole'+key).querySelectorAll('input'))el.checked=!el.disabled&&values.includes(el.value);
 }
 if(params.has('Refs'))poleWavesEnabled.set(query.shape+'/'+query.wave,new Set(params.get('Refs').split(',').map(Number)));
 sizeChoices.set(sizeScope('pole'),{defaultChecked:!params.has('Sizes'),exceptions:new Set((params.get('Sizes')||'').split(',').filter(Boolean))});
 await loadPole();
 set('Baseline');await drawSizeErrors();
 return true;
}
