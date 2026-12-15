'use strict';

async function exportSelectedSeries(button, kind, fromPole=false, limitAngles=false){
 const rows=fromPole?poleSelection.filter(r=>r.method==='PO'):matchingCurves.filter(r=>!omitted.has(r.id));
 if(!rows.length)throw Error('Выберите хотя бы один расчёт'+(fromPole?' физической оптики.':'.'));
 const body={kind,ids:rows.map(r=>r.id)};
 if(limitAngles){
  body.intervals={};
  for(const method of new Set(rows.map(r=>r.method||'PO'))){
   const ranges=readMatrixAngles(method);
   if(!ranges)throw Error('Проверьте выбранные диапазоны θ.');
   body.intervals[method]=ranges;
  }
 }
 button.disabled=true;
 try{
  const response=await fetch('/api/matrix-series/export',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)});
  if(!response.ok)throw Error((await response.json()).detail||'Не удалось подготовить таблицу.');
  const url=URL.createObjectURL(await response.blob()),link=document.createElement('a');
  link.href=url;
  link.download=(response.headers.get('Content-Disposition')||'').match(/filename="([^"]+)"/)?.[1]||'matrices.tsv';
  link.click();setTimeout(()=>URL.revokeObjectURL(url),60000);
  notice('Таблица TSV скачана. Расчётов: '+response.headers.get('X-Matrix-Count')+' из '+rows.length+', размеров: '+response.headers.get('X-Size-Count')+'.');
 }finally{button.disabled=false}
}
for(const [id,kind] of [['seriesTable','all'],['seriesBackTable','back'],['download','all']]){
 const button=$(id);
 button.onclick=guarded(()=>exportSelectedSeries(button,kind,false,id==='download'));
}
const poleSeriesButton=$('poleSeriesTable');
function enablePoleExport(){
 poleSeriesButton.disabled=!poleSelection.some(r=>r.method==='PO');
}
poleSeriesButton.onclick=guarded(()=>exportSelectedSeries(poleSeriesButton,'back',true).finally(enablePoleExport));

$('chartPoints').onclick=guarded(()=>{
 const charts=$('multiPlots').hidden?[$('plot')]:[...$('multiPlots').querySelectorAll('.singlePlot')];
 const rows=['size_um\ttheta_deg\tvalue\telement\tnormalization\tsample\tmethod\tshape\twavelength_um\tmatrix_id'];
 for(const chart of charts){
  for(const trace of chart.data||chart.exportFigure?.().traces||[]){
   if(trace.visible===false||trace.visible==='legendonly')continue;
   const m=trace.meta;
   for(let i=0;i<trace.x.length;i++){
    if(!Number.isFinite(trace.x[i])||!Number.isFinite(trace.y[i]))continue;
    const sample=trace.customdata[i]?'interpolated_boundary':'matrix_node';
    rows.push([m.size,trace.x[i],trace.y[i],m.element,m.ratio?'over_M11':'raw',sample,m.method,m.shape,m.wave,m.id].join('\t'));
   }
  }
 }
 if(rows.length===1)throw Error('Для выгрузки включите хотя бы одну кривую с данными.');
 const a=document.createElement('a');
 a.href=URL.createObjectURL(new Blob([rows.join('\n')+'\n'],{type:'text/tab-separated-values;charset=utf-8'}));
 a.download='angular_plot_points.tsv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),60000);
});
