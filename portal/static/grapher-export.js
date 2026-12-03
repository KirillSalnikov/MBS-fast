'use strict';

function grapherSnapshot(div, fallbackTitle) {
  const model = div.data?.length ? {traces:div.data,layout:div.layout} : div.exportFigure?.();
  if (!model) return null;
  const layout = model.layout;
  const canvas = document.createElement('canvas').getContext('2d');
  function color(value) {
    canvas.fillStyle = '#35415a';
    canvas.fillStyle = value || '#35415a';
    return canvas.fillStyle;
  }
  function axis(name) {
    const live = div._fullLayout?.[name], base = layout[name] || {};
    return {
      title:base.title?.text || '', type:live?.type || base.type || 'linear',
      range:live?.range || base.range || null, domain:base.domain || [0,1]
    };
  }
  const axes = {yaxis:axis('yaxis')};
  const traces = model.traces.filter(t => t.visible !== false && t.visible !== 'legendonly').map(t => {
    const xaxis = t.xaxis || 'x';
    const key = 'xaxis' + xaxis.slice(1);
    axes[key] = axis(key);
    return {
      name:t.meta?.legendLabel || t.name, xaxis, x:Array.from(t.x), y:Array.from(t.y), mode:t.mode,
      line:{color:color(t.line?.color),width:t.line?.width || 2,dash:t.line?.dash || 'solid'},
      marker:{color:color(t.marker?.color || t.line?.color),size:t.marker?.size || 7,symbol:t.marker?.symbol || 'circle'},
      legendgroup:t.legendgroup || t.name, showlegend:t.showlegend !== false
    };
  });
  if (!traces.length) return null;
  return {title:fallbackTitle, axes, traces};
}

for (const button of document.querySelectorAll('[data-grapher-export]')) {
  button.onclick=guarded(async () => {
    const pole = button.dataset.grapherExport === 'pole';
    const separate = !pole && !document.getElementById('multiPlots').hidden;
    const divs = separate ? Array.from(document.querySelectorAll('#multiPlots .singlePlot')) :
      [document.getElementById(pole ? 'polePlot' : 'plot')];
    const charts = divs.map(div => grapherSnapshot(div, separate ?
      div.parentElement.querySelector('h3').textContent : pole ?
      div.dataset.title : document.getElementById('chartScope').textContent)).filter(Boolean);
    if (!charts.length) throw Error('Сначала постройте график и включите хотя бы одну кривую.');
    button.disabled=true;
    try {
      const res=await fetch('/api/exports/grapher',{method:'POST',headers:{'Content-Type':'application/json'},
        body:JSON.stringify({kind:pole?'backscatter':'angular',charts})});
      if (!res.ok) throw Error((await res.json().catch(()=>({}))).detail || 'Не удалось подготовить проект Grapher.');
      const url=URL.createObjectURL(await res.blob()), link=document.createElement('a');
      link.href=url;link.download=(res.headers.get('Content-Disposition')||'').match(/filename="([^"]+)"/)?.[1]||'mbs.bas';link.click();
      if(link.download.endsWith('.bas'))notice('В Grapher 11 выберите Developer → Recorder → Run и укажите скачанный BAS. В новых версиях можно выбрать Automation → Scripts → Run.');
      setTimeout(()=>URL.revokeObjectURL(url),30000);
    } finally {button.disabled=pole&&($('poleImageActions').hidden||!poleDataset)}
  });
}
