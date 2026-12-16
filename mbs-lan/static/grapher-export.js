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
  const visible = model.traces.filter(t => t.visible !== false && t.visible !== 'legendonly');
  const traces = visible.map(t => {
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
  function common(field) {
    const values = new Set(visible.map(t => t.meta?.[field]));
    return values.size === 1 ? visible[0].meta?.[field] : 'mixed';
  }
  const pole = div.id === 'polePlot';
  const shape = pole ? $('poleShape').value : common('shape');
  const wave = pole ? $('poleWave').value : common('wave');
  const nm = Number(wave)>0 ? Math.round(Number(wave)*1000)+'nm' : '';
  const element = axes.yaxis.title.match(/^(?:M[1-4][1-4]|LDR)(?:\s*\/\s*M11)?/)?.[0];
  const fileLabel = [pole?div.dataset.sizeScope:common('method'),shape,nm,
    element?.replace(/\s*\/\s*/, '_over_') || (pole?$('poleElement').value:'matrix')].filter(Boolean).join('_');
  return {title:fallbackTitle, axes, traces, fileLabel};
}

async function refreshGrapherFormats() {
  let online=false;
  try {
    const res=await fetch('/api/exports/grapher',{cache:'no-store'});
    online=res.ok && (await res.json()).format==='gpj';
  } catch { /* Offline kit is the default when the Windows worker is unavailable. */ }
  for(const button of document.querySelectorAll('[data-grapher-export]:not([data-format="bas"])')) {
    button.dataset.format=online?'gpj':'gpj-kit';
    button.textContent=online?'Скачать GPJ':'Собрать GPJ · ZIP';
    button.title=online?'Готовый проект с данными':'Сборщик v3 для Windows Script Host. Распакуйте ZIP и запустите Build-GPJ.cmd';
  }
}
refreshGrapherFormats();
window.addEventListener('focus', refreshGrapherFormats);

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
    const format=button.dataset.format;
    button.dataset.busy='1';
    button.disabled=true;
    try {
      const res=await fetch('/api/exports/grapher',{method:'POST',headers:{'Content-Type':'application/json'},
        body:JSON.stringify({kind:pole?'size':'angular',charts,format})});
      if (res.status===503) await refreshGrapherFormats();
      if (!res.ok) throw Error((await res.json().catch(()=>({}))).detail || 'Не удалось подготовить проект Grapher.');
      const url=URL.createObjectURL(await res.blob()), link=document.createElement('a');
      link.href=url;link.download=(res.headers.get('Content-Disposition')||'').match(/filename="([^"]+)"/)?.[1]||('mbs.'+(format==='gpj-kit'?'zip':format));link.click();
      if(link.download.endsWith('.zip'))notice('Распакуйте ZIP целиком и запустите Build-GPJ.cmd в папке этой выгрузки. Готовые графики останутся в Projects после закрытия окна проверки.');
      if(link.download.endsWith('.bas'))notice('В Grapher 11 выберите Developer → Recorder → Run и укажите скачанный BAS. В новых версиях можно выбрать Automation → Scripts → Run.');
      setTimeout(()=>URL.revokeObjectURL(url),30000);
    } finally {
      delete button.dataset.busy;
      button.disabled=pole&&($('poleImageActions').hidden||!poleDataset);
    }
  });
}
