/* A missing matrix element is kept missing throughout import and plotting. */
(() => {
  "use strict";
  const elements = Array.from({length:16}, (_, k) => 'M' + (1 + (k >> 2)) + (1 + k % 4));
  const canonical = value => value.trim().toLowerCase().replace(/[_\s]/g, '');
  function split(line, sep) {
    if (!sep) return line.trim().split(/\s+/);
    const cells = [];
    let field = '', quoted = false;
    for (let i=0; i<line.length; i++) {
      const c=line[i];
      if(c==='"' && quoted && line[i+1]==='"') {field+='"'; i++;}
      else if(c==='"') quoted=!quoted;
      else if(c===sep && !quoted){cells.push(field.trim()); field='';}
      else field+=c;
    }
    if(quoted) throw Error('Незакрытые кавычки в строке');
    cells.push(field.trim());
    return cells;
  }
  function number(cell) {
    if(cell==null || cell.trim()==='') return null;
    const value=Number(cell.replace(/[dD]([+-]?\d+)$/, 'e$1'));
    if(!Number.isFinite(value)) throw Error('Некорректное число «'+cell+'»');
    return value;
  }
  function parse(text) {
    let columns, sep, layout;
    const rows=[];
    for(const [lineNo,raw] of text.replace(/^\uFEFF/,'').split(/\r?\n/).entries()){
      let line=raw.trim();
      if(!line) continue;
      const comment=line.startsWith('#');
      if(comment) {
        line=line.slice(1).trim();
        if(columns || !/\b[MS]_?11\b/i.test(line)) continue;
      }
      try {
        if(!columns) {
          sep=['\t', ';', ','].find(c=>line.includes(c));
          const cells=split(line,sep);
          if(cells.some(c=>/^[ms]_?[1-4][1-4]$/i.test(c))){
            columns=cells.map(canonical);
          } else {
            if(comment) continue;
            if(![17,18].includes(cells.length) || number(cells[0])===null)
              throw Error('Нужен заголовок с M11 и углом или размером');
            columns=['theta',...(cells.length===18?['weight']:[]),...elements.map(canonical)];
          }
          const index=(...names)=>columns.findIndex(v=>names.includes(v));
          layout={theta:index('theta','thetadeg','scangle','angle','angledeg','θ'),size:index('sizeum','size','dmax','dmaxum','lum'),
                  shape:index('shape'),wave:index('wavelengthum','wavelength','lambdaum'),method:index('method'),mode:index('mode'),id:index('id'),
                  indices:elements.map(e=>index(canonical(e),canonical(e).replace('m','s')))};
          if(layout.indices[0]<0 || (layout.theta<0 && layout.size<0)) throw Error('Нужны M11 и theta_deg или size_um');
          if(cells.some(c=>/^[ms]_?[1-4][1-4]$/i.test(c))) continue;
        }
        const cells=split(sep && !comment ? raw : line,sep);
        if(cells.length!==columns.length) throw Error('Число столбцов отличается от заголовка');
        const theta=layout.theta<0?180:number(cells[layout.theta]);
        const size=layout.size<0?null:number(cells[layout.size]);
        if(theta===null || theta<0 || theta>180) throw Error('Угол вне диапазона 0–180°');
        if(layout.size>=0 && !(size>0)) throw Error('Нужен положительный размер');
        const m=layout.indices.map(i=>i<0?null:number(cells[i]));
        if(m[0]===null) throw Error('Пропущен M11');
        rows.push({theta,size,m,shape:cells[layout.shape]||'',wave:cells[layout.wave]||'',method:cells[layout.method]||'',mode:cells[layout.mode]||'',run:cells[layout.id]||''});
      } catch(err){throw Error('Строка '+(lineNo+1)+'. '+err.message);}
    }
    if(!rows.length) throw Error('Нет строк матрицы');
    return {rows, poleOnly:layout.theta<0};
  }
  function series(files, {mode,element,normalized,log}) {
    const groups=new Map(), notes=new Set(), index=elements.indexOf(element);
    for(const f of files) {
      if(mode==='angle' && f.poleOnly) continue;
      for(const row of f.rows) {
        if(mode==='pole' && row.theta!==180) continue;
        const size=row.size??f.size;
        if(mode==='pole' && !(size>0)) {notes.add('Для '+f.name+' укажите размер в мкм.');continue;}
        const y0=row.m[index];
        if(y0===null || (normalized && index>0 && row.m[0]===0)) continue;
        const y=normalized && index>0?y0/row.m[0]:y0;
        if(!Number.isFinite(y) || (log && y<=0)){notes.add('Непредставимые в выбранном масштабе точки пропущены.');continue;}
        const key=JSON.stringify([f.slot,row.shape,row.wave,row.method,row.mode,...(mode==='pole'?[]:[f.id,size,row.run])]);
        if(!groups.has(key)) groups.set(key,{slot:f.slot,label:[f.label,row.method,row.mode,row.shape,row.wave && ('λ '+row.wave), mode==='angle' && (size==null?f.name:size+' мкм')].filter(Boolean).join(' · '),points:[]});
        groups.get(key).points.push([mode==='pole'?size:row.theta,y]);
      }
    }
    for(const g of groups.values()) g.points.sort((a,b)=>a[0]-b[0]);
    return {groups:[...groups.values()],notes:[...notes]};
  }
  const api={elements,parse,series};
  if(typeof module!=='undefined' && module.exports) module.exports=api;
  else globalThis.MatrixData=api;
})();
