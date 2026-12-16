"""Expand geometry columns by position. Keep the primary dimension and its partners together."""
from decimal import Decimal, InvalidOperation
import re

import parameters


LIMIT = 256


def number(raw, label):
    value = str(raw).strip().replace(',', '.')
    if not re.fullmatch(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?', value):
        raise ValueError(f'{label} — проверьте число «{value[:40]}».')
    try:
        v = Decimal(value)
    except InvalidOperation:
        raise ValueError(f'{label} — требуется число.') from None
    if not Decimal('0.000001') <= v <= 1000000:
        raise ValueError(f'{label} — допустимы значения от 0,000001 до 1 000 000.')
    return v


def values(raw, field):
    label=field['label']
    if isinstance(raw,dict):
        if set(raw)!={'min','max','step'}:
            raise ValueError(f'{label} — заполните начало, конец и шаг.')
        start,stop,step=(number(raw[k],label) for k in ('min','max','step'))
        if stop<start or stop-start>=LIMIT*step:
            raise ValueError(f'{label} — проверьте диапазон. Допустимо до {LIMIT} значений.')
        return [float(start+i*step) for i in range(1+int((stop-start)/step))]
    if isinstance(raw,str):
        raw=re.split(r'[;\s]+',raw.strip()) if raw.strip() else []
    elif not isinstance(raw,list):
        raw=[] if raw is None else [raw]
    if not raw and field['key']!='size_um':
        return [field['default']]
    if not 1<=len(raw)<=LIMIT:
        raise ValueError(f'{label} — укажите от 1 до {LIMIT} значений.')
    return [float(number(v,label)) for v in raw]


def expand(body):
    base=body.get('params',{})
    if not isinstance(base,dict):
        raise ValueError('Некорректные параметры частицы.')
    shape=base.get('shape','droxtal')
    if not isinstance(shape,str) or shape not in parameters.SHAPE_BY_NAME:
        raise ValueError('Неизвестная форма частицы.')
    fields=parameters.SHAPE_BY_NAME[shape]['fields']
    dims=body.get('dimensions')
    legacy=dims is None
    if legacy:
        mode=body.get('size_mode','list')
        if mode=='range':
            primary={k:body.get('size_'+k) for k in ('min','max','step')}
        elif mode=='list':
            primary=body.get('sizes')
        else:
            raise ValueError('Неизвестный способ задания размеров.')
        dims={'size_um':primary}
    if not isinstance(dims,dict) or set(dims)-{f['key'] for f in fields}:
        raise ValueError('Проверьте параметры выбранной формы.')
    columns={f['key']:values(dims.get(f['key'],base.get(f['key'])),f) for f in fields}
    if legacy and all(len(v)==1 for k,v in columns.items() if k!='size_um'):
        columns['size_um']=sorted(set(columns['size_um']))
    count=max(map(len,columns.values()))
    if any(len(v) not in (1,count) for v in columns.values()):
        lengths=', '.join(f"{f['label'].split(',')[0]} — {len(columns[f['key']])}" for f in fields if len(columns[f["key"]])>1)
        raise ValueError(f'Число значений не совпадает. {lengths}. Для каждого параметра введите одно значение или список длиной {count}.')
    scale=body.get('droxtal_scale',False)
    if type(scale) is not bool or (scale and shape!='droxtal'):
        raise ValueError('Масштаб SCALE доступен для дроксталла.')
    rows=[]
    for i in range(count):
        row={key:col[0 if len(col)==1 else i] for key,col in columns.items()}
        if scale:
            row['size_um']*=2
        try:
            if row['size_um']>1e6:
                raise ValueError('Dmax превышает 1 000 000 мкм.')
            parameters._dimensions(shape,row,'input.dat')
        except ValueError as exc:
            raise ValueError(f'Набор №{i+1}. {exc}') from exc
        rows.append(row)
    return rows


def label(shape, p):
    def value(x):
        return parameters._fmt(x).replace('.',',')
    size=p['size_um']
    if shape in ('bullet','column','hollow','two_columns','rosette_custom','rosette_separate'):
        d=p.get('diameter_um')
        if d is None:
            d=round(2.31*size**.63,2) if shape=='bullet' else 7
        text=f'L = {value(size)} · D = {value(d)} мкм'
        if shape=='hollow':
            text+=f" · полость {value(p.get('cavity_deg',30))}°"
        if shape in ('rosette_custom','rosette_separate'):
            cap=p.get('cap_um')
            text+=' · H = '+(value(cap)+' мкм' if cap else 'авто')
    else:
        text=f'Dmax = {value(size)} мкм'
        if shape=='droxtal':
            text+=f' · SCALE = {value(size/2)}'
    if p.get('k_eq') is not None:
        text='Исх. '+text+' → ka_eq = '+value(p['k_eq'])
    return text
