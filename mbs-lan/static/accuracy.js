'use strict';

// FullAuto stores 1e100 for an unavailable bound. Keep the raw journal
// intact and leave gaps in plots, including in previously archived runs.
function unavailableBound(x){
  return typeof x==='number' && (!Number.isFinite(x)||Math.abs(x)>=1e99);
}
function errorPercent(x,digits=3,missing='Нет оценки'){
  if(x==null)return '—';
  return unavailableBound(x)?missing:fmt(100*x,digits)+'%';
}
function estimatePoint(x,asPercent){
  if(!Number.isFinite(x)||unavailableBound(x))return null;
  return asPercent?100*x:x;
}

function queueAccuracy(j) {
  const native = errorPercent(j.error,3,j.state==='running'?'Ошибка пока не определена':'Ошибка не определена');
  const limit = j.target_percent == null ? '' : '<small>Допуск ' + fmt(j.target_percent, 4) + '%</small>';
  const a = j.acceptance;
  if (j.go_intervals) return native+limit+'<small>Контроль · '+(j.go_control?j.go_control.map(v=>fmt(v,3)+'°').join('–'):'все углы')+'</small>';
  if (!a) return native + limit + (j.launch_target_percent == null ? '' : '<small>Исходный допуск '+fmt(j.launch_target_percent, 4)+'%</small>');
  const launch = '<small>Оценка запуска на ' + fmt(j.launch_target_percent, 4) + '%: ' + native + '</small>';
  if (a.state !== 'evaluated') return (a.state === 'awaiting' ? 'Ожидание матрицы' : 'Оценка матрицы недоступна') + limit + launch;
  const tests = a.violations == null ? 'Проверка угловой сетки не пройдена' : 'Парных проверок за допуском: ' + a.violations;
  return errorPercent(a.bound) + limit + '<small>Матрица раунда ' + a.round + ' · ' + tests + '</small>' + (a.interpolation == null ? '' : '<small>Интерполяция: ' + errorPercent(a.interpolation) + '</small>') + launch;
}
