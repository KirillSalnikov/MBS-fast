"use strict";
const $=id=>document.getElementById(id);
const files=[];
const names=['Метод 1','Метод 2'];
let nextId=0;
function node(tag,text){const n=document.createElement(tag);if(text!=null)n.textContent=text;return n;}
for(let slot=0;slot<2;slot++){
  const card=node('article');card.className='card';
  const label=node('label','Название метода');const name=node('input');name.value=names[slot];label.append(name);card.append(label);
  name.oninput=()=>{names[slot]=name.value.trim()||'Метод '+(slot+1);draw();};
  const upload=node('input');upload.type='file';upload.multiple=true;upload.accept='.dat,.csv,.tsv,.txt';upload.setAttribute('aria-label','Файлы метода '+(slot+1));
  const list=node('div'),error=node('div');error.className='error';error.setAttribute('role','alert');card.append(upload,list,error);$('methods').append(card);
  upload.onchange=async()=>{
    const errors=[];
    for(const source of Array.from(upload.files)){
      try{
        const data=MatrixData.parse(await source.text());
        const file={...data,id:++nextId,slot,name:source.name,size:null};files.push(file);
        const row=node('div');row.className='file';
        row.append(node('span',source.name+' · '+data.rows.length+' строк'+(data.poleOnly?' · 180°':'')));
        if(data.rows.some(r=>r.size===null)){
          const size=node('input');size.type='number';size.min='0';size.step='any';size.placeholder='мкм';
          size.setAttribute('aria-label','Размер частицы в мкм для '+source.name);
          size.oninput=()=>{file.size=size.valueAsNumber>0?size.valueAsNumber:null;draw();};row.append(size);
        }
        const remove=node('button','Убрать');remove.onclick=()=>{files.splice(files.indexOf(file),1);row.remove();draw();};
        row.append(remove);list.append(row);
      }catch(e){errors.push(source.name+' — '+e.message);}
    }
    error.textContent=errors.join('\n');upload.value='';draw();
  };
}
MatrixData.elements.forEach(k=>$('element').add(new Option(k,k)));
const palettes=[['#036688','#138588','#3059ac','#196247'],['#ad491f','#b64065','#864997','#905c1d']];
function svgNode(parent,type,attrs,text){
  const n=document.createElementNS('http://www.w3.org/2000/svg',type);
  for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);
  if(text!=null)n.textContent=text;parent.append(n);return n;
}
function draw(){
  const mode=$('mode').value, element=$('element').value,log=$('scale').value==='log',normalized=$('norm').checked;
  $('norm').disabled=element==='M11';
  const {groups,notes}=MatrixData.series(files.map(f=>({...f,label:names[f.slot]})),{mode,element,normalized,log});
  const chart=$('chart'),legend=$('legend');chart.replaceChildren();legend.replaceChildren();
  $('status').textContent=[groups.length?'Серий на графике: '+groups.length:files.length?(mode==='pole'?'Нет подходящих значений при θ = 180°.':'Нет точек для выбранного элемента.'):'Выберите файл первого или второго метода.',...notes].join(' ');
  if(!groups.length)return;
  const svg=svgNode(chart,'svg',{viewBox:'0 0 920 400',role:'img','aria-label':element+(mode==='pole'?' при 180° по размеру':' по углу')});
  const display=y=>log?Math.log10(y):y;
  let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
  for(const g of groups)for(const [x,y] of g.points){xmin=Math.min(xmin,x);xmax=Math.max(xmax,x);ymin=Math.min(ymin,display(y));ymax=Math.max(ymax,display(y));}
  if(xmin===xmax){xmin-=0.5;xmax+=0.5;}
  if(ymin===ymax){const pad=log?0.25:Math.abs(ymin)*0.05||0.5;ymin-=pad;ymax+=pad;}
  const xp=x=>90+(x-xmin)/(xmax-xmin)*795,yp=y=>345-(display(y)-ymin)/(ymax-ymin)*305;
  const fmt=v=>Math.abs(v)>0 && (Math.abs(v)<.001 || Math.abs(v)>=1e5)?v.toExponential(2):String(Number(v.toPrecision(5)));
  for(let i=0;i<=5;i++){
    const t=i/5, y=345-t*305, x=90+t*795, val=ymin+t*(ymax-ymin);
    svgNode(svg,'line',{x1:90,x2:885,y1:y,y2:y,stroke:'#d7dfe4'});
    svgNode(svg,'text',{x:80,y:y+4,'text-anchor':'end','font-size':14},fmt(log?10**val:val));
    svgNode(svg,'text',{x,y:367,'text-anchor':'middle','font-size':14},fmt(xmin+t*(xmax-xmin)));
  }
  svgNode(svg,'text',{x:90,y:22},element+(element!=='M11'&&normalized?' / M11':''));
  svgNode(svg,'text',{x:480,y:394,'text-anchor':'middle'},mode==='pole'?'Размер, мкм':'Угол рассеяния θ, °');
  const indices=[0,0];
  for(const g of groups){
    const color=palettes[g.slot][indices[g.slot]++%palettes[g.slot].length];
    // Multiple values at the same abscissa may be independent runs. Draw them as points.
    const duplicates=g.points.some(([x],i)=>i>0 && x===g.points[i-1][0]);
    if(!duplicates && g.points.length>1){
      svgNode(svg,'polyline',{points:g.points.map(([x,y])=>xp(x).toFixed(2)+','+yp(y).toFixed(2)).join(' '),fill:'none',stroke:color,'stroke-width':2,'stroke-dasharray':g.slot?'8 3':'none'});
    }
    if(duplicates || mode==='pole' || g.points.length<3){
      for(const [x,y] of g.points){const pt=svgNode(svg,'circle',{cx:xp(x),cy:yp(y),r:g.slot?3:4,fill:color});svgNode(pt,'title',{},g.label+' · '+fmt(x)+', '+fmt(y));}
    }
    const label=node('span'),swatch=node('i');swatch.style.borderColor=color;if(g.slot)swatch.style.borderTopStyle='dashed';label.append(swatch,document.createTextNode(g.label));legend.append(label);
  }
}
$('element').onchange=()=>{$('scale').value=$('element').value==='M11'?'log':'linear';draw();};
for(const id of ['mode','scale','norm'])$(id).onchange=draw;
draw();
