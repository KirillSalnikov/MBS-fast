'use strict';

const launchUI=(()=>{
 const missing='В архиве нет исходной команды запуска.';
 let visible=[];
 function render(data){
   if(data.error)return '<p class="warn">'+esc(data.error)+'</p>';
   if(!data.steps?.length)return '<p class="muted">'+esc(missing)+'</p>';
   return data.steps.map(s=>'<section class="launchStep"><div><strong>'+esc(s.label)+'</strong>'+
     (s.command?'<button type="button" class="secondary copyPath" data-value="'+esc(s.command)+'">Копировать</button>':'')+
     '</div>'+(s.command?'<pre class="historyDetails">'+esc(s.command)+'</pre>':'<p>'+esc(missing)+'</p>')+'</section>').join('');
 }
 function historyBlock(r){
   if(!r.started&&['waiting','pending','queued','submitted','cancelled'].includes(r.state))
     return '<p class="muted">Задача ещё не запускалась.</p>';
   const steps=[['Подготовка диполей PIP',r.pip_command],['Исходный запуск',r.original_command],
     [r.original_command?'Возобновление':r.group_leader?'Общий запуск группы углов':'Запуск',r.command]].filter(a=>a[1]).map(([label,command])=>({label,command}));
   return render({steps});
 }
 function setSeries(series,plot){
   const on=plot?new Set(plot.data.filter(t=>t.visible!==false&&t.visible!=='legendonly').map(t=>t.meta.id)):null;
   const byId=new Map();
   for(const {item,index} of series){
     if(on&&!on.has(item.id))continue;
     if(!byId.has(item.id))byId.set(item.id,{row:item.matrix,color:seriesColor(index),elements:new Set()});
     byId.get(item.id).elements.add(item.element);
   }
   visible=[...byId.values()].map(({row,color,elements})=>({row,color,label:curveName(row,[...elements].join(', '))}));
   const b=$('lineCommands');
   b.disabled=!visible.length;
   b.textContent='Команды запуска'+(visible.length?' · '+visible.length:'');
 }
 async function load(entries,root){
   const sections=entries.map(({row,label,color})=>{
     const block=document.createElement('section');
     block.className='launchEntry';
     const title=document.createElement('h3');
     title.textContent=label;
     if(color)title.style.borderLeft='5px solid '+color;
     const body=document.createElement('div');
     body.textContent='Читаю команду…';
     block.append(title,body);
     root.append(block);
     return {row,label,body};
   });
   const text=[];
   for(let i=0;i<sections.length;i+=48){
     if(!root.isConnected)return;
     const batch=sections.slice(i,i+48);
     const matrices=Object.fromEntries(batch.map(({row})=>[row.id,row.sha256||null]));
     let data;
     try{data=await api('launch-commands',{matrices})}
     catch(err){data=Object.fromEntries(batch.map(({row})=>[row.id,{error:err.message}]))}
     for(const {row,label,body} of batch){
       const d=data[row.id]||{};
       body.innerHTML=render(d);
       text.push(label,row.id,...(d.steps?.length?d.steps.flatMap(s=>[s.label,s.command||missing]):[d.error||missing]),'');
     }
   }
   return text.join('\n');
 }
 function show(entries){
   if(!entries.length)return;
   const seq=openInspect('Команды запуска',entries.length===1?entries[0].row.id:'Матриц на графике · '+entries.length);
   dialog.scrollTop=0;
   const root=document.createElement('div'),save=document.createElement('button');
   save.type='button';save.textContent='Скачать команды · TXT';save.className='secondary';save.disabled=true;
   $('inspectBody').replaceChildren(save,root);
   load(entries,root).then(text=>{
     if(seq!==inspectorSeq||!text)return;
     save.disabled=false;
     save.onclick=()=>{
       const a=document.createElement('a');
       a.href=URL.createObjectURL(new Blob([text],{type:'text/plain;charset=utf-8'}));
       a.download='launch_commands.txt';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
     };
   });
 }
 function one(row,element){
   if(row)show([{row,label:curveName(row,element||'')}]);
 }
 function bindPlot(plot){
   if(plot.launchListener)plot.removeListener('plotly_click',plot.launchListener);
   plot.launchListener=e=>{
     const meta=e.points[0]?.data?.meta;
     const item=visible.find(p=>p.row.id===meta?.id);
     if(item)one(item.row,meta.element);
   };
   plot.on('plotly_click',plot.launchListener);
 }
 $('lineCommands').onclick=()=>show(visible);
 $('fileCommand').onclick=()=>one(shownMatrix);
 $('curveList').addEventListener('click',e=>{
   const button=e.target.closest('[data-launch]');
   if(button)one(matchingCurves.find(r=>r.id===button.dataset.launch));
 });
 return {setSeries,one,bindPlot,historyBlock,load};
})();
