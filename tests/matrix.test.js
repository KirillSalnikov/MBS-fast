const test=require('node:test');
const assert=require('node:assert/strict');
const {parse,series}=require('../viewer/matrix.js');
const file=(s,slot=0)=>({...parse(s),slot,id:slot,label:'Метод '+(slot+1),name:'matrix.dat'});
test('MBS, заголовок с весом, Fortran exponent, неполная матрица',()=>{
 const f=file('# theta 2pi*dcos M11 M22\n180 0 3D+0 2');assert.equal(f.rows[0].m[5],2);assert.equal(f.rows[0].m[1],null);
 assert.equal(parse('0 '+Array(16).fill(1).join(' ')).rows[0].m.length,16);
});
test('сравнение двух методов при 180°, размер объединён, 179.99° исключён',()=>{
 const a=file('size_um\ttheta_deg\tM11\tM12\tlabel\n10\t179.99\t123\t4\t\n20\t180\t12\t-3\t\n10\t180\t4\t-3\t');
 const b=file('size_um,M11,M12\n10,3,-2',1);
 const r=series([a,b],{mode:'pole',element:'M12',normalized:true,log:false});
 assert.deepEqual(r.groups.map(g=>g.points),[[[10,-.75],[20,-.25]],[[10,-2/3]]]);
 assert.equal(series([a,b],{mode:'angle',element:'M11',log:true}).groups.length,2);
});
test('размер отдельного DAT, нулевой знаменатель, ошибки разбора',()=>{
 const a=file('theta M11 M44\n180 0 1');
 assert.equal(series([a],{mode:'pole',element:'M44'}).groups.length,0);
 a.size=5;assert.deepEqual(series([a],{mode:'pole',element:'M44'}).groups[0].points,[[5,1]]);
 assert.equal(series([a],{mode:'pole',element:'M44',normalized:true}).groups.length,0);
 assert.throws(()=>parse('theta M11\n200 1'),/Строка 2/);
});
