'use strict';

function addChartImageButtons(container, plot, getTitle) {
  for (const format of ['png', 'jpg']) {
    const button = document.createElement('button');
    button.type = 'button';
    button.className = 'secondary';
    button.textContent = 'Сохранить ' + format.toUpperCase();
    button.onclick = guarded(async () => {
      button.disabled = true;
      try {
        await saveChartImage(plot, getTitle(), format);
      } finally {
        button.disabled = false;
      }
    });
    container.append(button);
  }
}

async function saveChartImage(plot, title, format) {
  if (!plot.data?.some(trace => trace.visible !== false && trace.visible !== 'legendonly')) {
    throw Error('Для сохранения нужна хотя бы одна видимая кривая.');
  }
  const {width, height, yaxis} = plot._fullLayout;
  const labels = plot.id === 'plot' ?
    Array.from($('matrixLegend').querySelectorAll('button[aria-pressed="true"]'), button => ({
      text:button.textContent, color:button.querySelector('i').style.getPropertyValue('--line')
    })) : [];
  const canvas = document.createElement('canvas');
  const ctx = canvas.getContext('2d');
  const legendFont = '13px sans-serif';
  ctx.font = legendFont;
  let x = 14, y = 18;
  const entries = labels.map(label => {
    const span = Math.min(width - 28, 30 + ctx.measureText(label.text).width);
    if (x > 14 && x + span > width - 14) { x = 14; y += 22; }
    const entry = {...label, x, y, span};
    x += span + 14;
    return entry;
  });
  const header = 38;
  const scale = 2;
  canvas.width = width * scale;
  canvas.height = (header + height + (entries.length ? y + 14 : 0)) * scale;
  const image = new Image();
  image.src = await Plotly.toImage(plot, {format:'png', width, height, scale});
  await image.decode();
  ctx.scale(scale, scale);
  ctx.fillStyle = '#fff';
  ctx.fillRect(0, 0, canvas.width / scale, canvas.height / scale);
  ctx.fillStyle = '#263349';
  ctx.font = 'bold 16px sans-serif';
  ctx.fillText(title, 14, 25, width - 28);
  ctx.drawImage(image, 0, header, width, height);
  ctx.font = legendFont;
  for (const entry of entries) {
    const baseline = header + height + entry.y;
    ctx.fillStyle = entry.color;
    ctx.fillRect(entry.x, baseline - 5, 20, 2);
    ctx.fillStyle = '#35415a';
    ctx.fillText(entry.text, entry.x + 26, baseline, entry.span - 26);
  }
  const blob = await new Promise(resolve => canvas.toBlob(resolve,
    format === 'jpg' ? 'image/jpeg' : 'image/png', 0.95));
  if (!blob) throw Error('Браузер не смог сохранить изображение.');
  const link = document.createElement('a');
  link.href = URL.createObjectURL(blob);
  link.download = (title + ' ' + (yaxis.title?.text || '')).replace(/[^\p{L}\p{N}.,°_-]+/gu, '_').slice(0, 140) + '.' + format;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 60000);
}

addChartImageButtons($('matrixImageActions'), $('plot'), () => $('chartScope').textContent || 'Угловая зависимость');
addChartImageButtons($('poleImageActions'), $('polePlot'), () => $('polePlot').dataset.title);
addChartImageButtons($('poleErrorImages'), $('poleErrorPlot'), () => $('poleErrorPlot').dataset.title);
