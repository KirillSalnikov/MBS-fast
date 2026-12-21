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
  const running=j.state==='running'&&j.method!=='adda';
  const p=j.live||{};
  let native=running?estimateHeadline(j):errorPercent(j.error,3,'Ошибка не определена');
  if(running&&p.angles){
    native+='<small class="ratioNote">Mij/M11 · '+fmt(p.angles.count,0)+' из '+fmt(p.angles.total,0)+' углов</small>';
  }else if(running&&p.unbounded_ratio){
    native+='<small>Нет оценки для Mij/M11</small>';
  }else if(running&&j.error==null&&p.matrix_round!=null&&p.matrix_error!=null&&!unavailableBound(p.matrix_error)){
    native+='<small>Матрица раунда '+fmt(p.matrix_round,0)+' · '+errorPercent(p.matrix_error)+'</small>';
  }
  const limit = j.target_percent == null ? '' : '<small>Допуск ' + fmt(j.target_percent, 4) + '%</small>';
  const a = j.acceptance;
  if (j.go_intervals) return native+limit+'<small>Контроль · '+(j.go_control?j.go_control.map(v=>fmt(v,3)+'°').join('–'):'все углы')+'</small>';
  if (!a) return native + limit + (j.launch_target_percent == null ? '' : '<small>Исходный допуск '+fmt(j.launch_target_percent, 4)+'%</small>');
  const launch = '<small>Оценка запуска на ' + fmt(j.launch_target_percent, 4) + '%: ' + native + '</small>';
  if (a.state !== 'evaluated') return (a.state === 'awaiting' ? 'Ожидание матрицы' : 'Оценка матрицы недоступна') + limit + launch;
  const tests = a.violations == null ? 'Проверка угловой сетки не пройдена' : 'Парных проверок за допуском: ' + a.violations;
  return errorPercent(a.bound) + limit + '<small>Матрица раунда ' + a.round + ' · ' + tests + '</small>' + (a.interpolation == null ? '' : '<small>Интерполяция: ' + errorPercent(a.interpolation) + '</small>') + launch;
}

function phaseText(j) {
  const phase=j.live?.phase||j.phase;
  const labels={
    checkpoint_restore:'Загрузка чекпоинта',calibrating:'Калибровка',selecting_depth:'Подбор глубины',depth_selection:'Подбор глубины',
    evaluating:'Расчёт матрицы',interpolation_validation:'Проверка интерполяции',
    phi_recheck:'Повторная проверка φ',correction_subround:'Уточнение поправок',
    final_checks:'Итоговая проверка',independent_validation:'Независимая проверка',
    physics_validation:'Проверка глубины и отсечений',prefix_assembly:'Сборка по ориентациям'
  };
  return Object.hasOwn(labels,phase)?labels[phase]:'Расчёт';
}

function needsEstimate(j) {
  if(j.state!=='running'||j.method==='adda')return false;
  const bound=j.acceptance?j.acceptance.bound:j.error;
  return bound==null||unavailableBound(bound);
}

function estimateHeadline(j) {
  const p=j.live||{};
  if(p.phase==='checkpoint_restore')return 'Ожидание данных';
  if(unavailableBound(j.error))return 'Ошибка пока не определена';
  if(j.error!=null)return errorPercent(j.error);
  if((p.phase||j.phase)==='calibrating')return 'Идёт калибровка';
  if(['selecting_depth','depth_selection'].includes(p.phase||j.phase))return 'Идёт подбор глубины';
  return p.matrix_round!=null?'Нет текущей оценки':'Ожидается первая оценка';
}

function queueStage(j) {
  if(j.state!=='running'||j.method==='adda'||(!j.live&&!j.phase))return '';
  const stamp=j.live?.updated;
  const updated=stamp&&new Date(stamp*1000).toDateString()!==new Date().toDateString()?dateTime(stamp):clock(stamp);
  return '<small class="phaseName">'+phaseText(j)+'</small>'+
    (stamp?'<small>Обновлено '+updated+'</small>':'');
}

function progressPanel(j) {
  if(!j||j.state!=='running'||j.method==='adda'||(!j.live&&!j.phase))return '';
  const p=j.live||{}, angles=p.angles, round=p.round??j.round;
  const hint=[], depth=[];
  const metric=(label,value,note)=>'<div><small>'+label+'</small><strong>'+value+'</strong><small>'+note+'</small></div>';
  if(p.phase==='checkpoint_restore'){
    hint.push('Процесс запущен. Ждём данных от нового контроллера.');
  }else if(angles){
    hint.push('В матрице раунда '+fmt(p.matrix_round,0)+' у <b>'+fmt(angles.count,0)+' из '+fmt(angles.total,0)+
      ' рассчитанных углов</b> 95%-й интервал для M11 включает ноль. Поэтому для отношений Mij/M11 пока нет конечной оценки ошибки.');
    hint.push('Наибольшая относительная неопределённость M11 среди этих углов — '+errorPercent(angles.peak,2)+
      ' при θ = '+fmt(angles.theta,5)+'°. Для уточнения нужны дополнительные ориентации.');
  }else if(p.unbounded_ratio){
    hint.push('Для отношений Mij/M11 пока нет конечной оценки ошибки. Разбивка по углам недоступна.');
  }else if(unavailableBound(j.error)){
    hint.push('Контроллер пока не смог оценить общую ошибку. Причина в текущем журнале не указана.');
  }else if(j.error==null&&p.matrix_round==null){
    hint.push('Оценка ошибки появится после расчёта матрицы и проверки статистики.');
  }
  if(j.acceptance?.state==='evaluated'&&j.acceptance.angular_pass===false){
    const count=j.acceptance.violations;
    hint.push('В раунде '+fmt(j.acceptance.round,0)+' не пройдена проверка угловой сетки.'+
      (count==null?'':' За пределами допуска '+fmt(count,0)+' пар углов.'));
  }else if(!j.acceptance&&p.matrix_round!=null&&j.error!=null&&!unavailableBound(j.error)){
    const failures=[];
    if(p.angular_sampling_pass===false)failures.push('угловой сетки');
    if(p.all_level_prefix_pass===false)failures.push('устойчивости при изменении числа ориентаций');
    if(failures.length)hint.push('В раунде '+fmt(p.matrix_round,0)+' не пройдена проверка '+failures.join(' и ')+'.');
    if(p.required_stable_passes>1&&p.pass_streak!=null){
      hint.push('Успешных проверок подряд в этом раунде — '+fmt(p.pass_streak,0)+' из '+fmt(p.required_stable_passes,0)+'.');
    }
  }
  if(j.depth_selection_fallback||p.depth_passed===false){
    depth.push('Пилот глубины не пройден.'+(j.n!=null?' Расчёт продолжается при n = '+fmt(j.n,0)+'.':''));
    if(p.reference_failed&&p.reference_depth!=null&&p.comparison_depth!=null&&p.budget!=null){
      depth.push('Контроль n = '+fmt(p.reference_depth,0)+' и '+fmt(p.comparison_depth,0)+
        (p.reference_upper95==null||unavailableBound(p.reference_upper95)?' не пройден.':' дал верхнюю оценку расхождения '+errorPercent(p.reference_upper95,2)+' при допуске на глубину '+errorPercent(p.budget)+'.'));
    }
  }
  const time=p.updated?'Данные контроллера от '+dateTime(p.updated):j.seen?'Опрос сервера от '+dateTime(j.seen):'';
  const published=p.matrix_round==null?'Пока нет данных':'Раунд '+fmt(p.matrix_round,0);
  const last=p.matrix_error!=null&&!unavailableBound(p.matrix_error)?'Ошибка матрицы '+errorPercent(p.matrix_error):'';
  const note=j.target_percent==null?'':'Допуск '+fmt(j.target_percent,4)+'%';
  const estimate=j.acceptance?(j.acceptance.state==='evaluated'?errorPercent(j.acceptance.bound):'Ожидается проверка'):estimateHeadline(j);
  return '<section class="liveProgress"><div class="liveHead"><b>'+phaseText(j)+(round!=null?' · раунд '+fmt(round,0):'')+
     '</b><small>'+(j.online===false?'Сервер недоступен. Последние данные. ':'')+esc(time)+'</small></div>'+
     '<div class="liveGrid">'+metric('Общая ошибка',estimate,note)+
     metric('Последняя матрица',published,[last,p.published?dateTime(p.published):''].filter(Boolean).join(' · '))+
     metric('Глубина отражений',j.n==null?'—':'n = '+fmt(j.n,0),p.depth_passed?'Пилот пройден':p.depth_passed===false?'Пилот не пройден':'')+
     (p.blocks!=null?metric('Блоков за этап',fmt(p.blocks,0),p.elapsed!=null?'Время этапа '+duration(p.elapsed):''):'')+'</div>'+
     (hint.length?'<p>'+hint.join(' ')+'</p>':'')+(depth.length?'<p class="depthWarning">'+depth.join(' ')+'</p>':'')+'</section>';
}

function checkpointNote(j){
  if(j.checkpoint_phase==='queued')return '<small>Ожидает продолжения с чекпоинта'+
    (j.checkpoint_time?' · '+esc(dateTime(j.checkpoint_time)):'')+'</small>';
  if(j.checkpoint_phase==='restored')return '<small>Продолжен с чекпоинта</small>';
  if(j.checkpoint_phase==='requested')return '<small>Запуск с чекпоинта</small>';
  return '';
}
