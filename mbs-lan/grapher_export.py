"""Export the visible scientific charts and reproducible Grapher project inputs."""
from pathlib import Path
import csv
import json
import math
import re
import tempfile
import shutil
import time
import uuid
import zipfile

from fastapi import HTTPException
from fastapi.responses import FileResponse
from starlette.background import BackgroundTask
from settings import CONFIG, local_path
from grapher_script import write_script


MAX_BODY_BYTES = 96 * 1024 * 1024
MAX_POINTS = 2_000_000
def require(condition, message):
    if not condition:
        raise ValueError(message)


def label(value):
    require(isinstance(value, str) and len(value) <= 1200, 'Слишком длинная подпись графика.')
    return value


def numeric(value):
    return type(value) in (int, float) and math.isfinite(value)


def interval(value):
    require(isinstance(value, list) and len(value) == 2 and all(numeric(x) for x in value)
            and value[0] != value[1], 'Неверный диапазон оси.')
    return value


def clean_axis(value):
    require(isinstance(value, dict) and value.get('type') in ('log', 'linear'), 'Неверный масштаб оси.')
    domain = interval(value.get('domain', [0, 1]))
    require(0 <= domain[0] < domain[1] <= 1, 'Неверное расположение панели.')
    axis = dict(title=dict(text=label(value.get('title', ''))), type=value['type'], domain=domain)
    if value.get('range') is not None:
        axis['range'] = interval(value['range'])
    return axis


def color(value):
    require(isinstance(value, str) and re.fullmatch(r'#[0-9a-fA-F]{6}', value), 'Неверный цвет линии.')
    return value


def clean_trace(value):
    require(isinstance(value, dict) and value.get('mode') in ('markers','lines','lines+markers'),
            'Неверный тип кривой.')
    x, y = value.get('x'), value.get('y')
    require(isinstance(x, list) and isinstance(y, list) and 0 < len(x) == len(y), 'Длины X и Y различаются.')
    require(all(n is None or numeric(n) for seq in (x,y) for n in seq), 'Некорректная координата.')
    line, marker = value['line'], value['marker']
    require(line['dash'] in ('solid', 'dash') and marker['symbol'] in ('circle','diamond')
            and all(numeric(n) and 0 < n <= 200 for n in (line['width'],marker['size'])),
            'Неверный стиль кривой.')
    return dict(x=x, y=y, name=label(value['name']), mode=value['mode'], xaxis=value.get('xaxis','x'),
                line=dict(color=color(line['color']), width=line['width'], dash=line['dash']),
                marker=dict(color=color(marker['color']),size=marker['size'],symbol=marker['symbol']),
                legendgroup=label(value.get('legendgroup',value['name'])), showlegend=bool(value.get('showlegend',True)))


def valid_charts(payload):
    require(isinstance(payload,dict) and payload.get('kind') in ('backscatter','angular','size'), 'Неизвестный график.')
    charts=payload.get('charts')
    require(isinstance(charts,list) and 0<len(charts)<=1000, 'Выберите графики для экспорта.')
    figures=[]
    points=0
    for chart in charts:
        axes=chart['axes']
        require(isinstance(axes,dict) and 'yaxis' in axes and
                all(k=='yaxis' or re.fullmatch(r'xaxis(?:[2-9][0-9]*)?',k) for k in axes), 'Неверные оси.')
        axes={k:clean_axis(v) for k,v in axes.items()}
        require(isinstance(chart['traces'],list) and chart['traces'], 'Включите хотя бы одну кривую.')
        traces=[]
        for raw in chart['traces']:
            t=clean_trace(raw)
            require(isinstance(t['xaxis'],str) and re.fullmatch(r'x(?:[2-9][0-9]*)?',t['xaxis'])
                    and 'xaxis'+t['xaxis'][1:] in axes, 'Ось кривой отсутствует.')
            points+=len(t['x'])
            require(points<=MAX_POINTS, 'Для одного проекта можно выбрать до двух миллионов точек.')
            traces.append(t)
        figures.append(dict(title=label(chart.get('title','')),axes=axes,traces=traces))
    return figures


def segments(trace):
    rows=[]
    for x,y in zip(trace['x'],trace['y']):
        if x is not None and y is not None:
            rows.append((x,y))
        elif rows:
            yield rows
            rows=[]
    if rows:
        yield rows


def native_axis(axis):
    return dict(axis,title=axis['title']['text'])


def chart_label(raw, chart):
    # Used only as a part of a filename. Never use a client-supplied path.
    text = label(raw.get('fileLabel', ''))
    if not text:
        text = chart['axes']['yaxis']['title']['text'].split(',')[0].replace('/', '_over_')
    return re.sub(r'[^A-Za-z0-9-]+', '_', text).strip('_-')[:46] or 'Graph'


def write_inputs(folder, payload):
    figures = valid_charts(payload)
    charts = []
    export_id = uuid.uuid4().hex[:12]
    data = folder / 'data'
    data.mkdir()
    for index, chart in enumerate(figures, 1):
        panels = {}
        serial = 0
        for trace in chart['traces']:
            axis = trace['xaxis']
            for rows in segments(trace):
                panel = panels.setdefault(axis, dict(xaxis=native_axis(chart['axes']['xaxis'+axis[1:]]), series=[]))
                serial += 1
                name = f'curve-{index:03d}-{serial:04d}.csv'
                with (data/name).open('w', encoding='ascii', newline='') as stream:
                    writer = csv.writer(stream)
                    writer.writerow(('X','Y'))
                    writer.writerows(rows)
                panel['series'].append(dict(file=name, name=trace['name'], mode=trace['mode'],
                    color=trace['line']['color'], dash=trace['line']['dash'], width=trace['line']['width'],
                    markerColor=trace['marker']['color'], markerSize=trace['marker']['size'], symbol=trace['marker']['symbol']))
        require(bool(panels), 'В выбранном графике нет конечных пар координат.')
        tag = chart_label(payload['charts'][index-1], chart)
        project = f'{index:02d}_{tag}_{export_id}'
        charts.append(dict(projectName=project, title=chart['title'],
                           yaxis=native_axis(chart['axes']['yaxis']), panels=list(panels.values())))
    (folder/'charts.json').write_text(json.dumps(charts, ensure_ascii=False), encoding='utf-8')
    description = tag if len(charts) == 1 else f'{len(charts)}-graphs'
    return f'{description}-{export_id}'


def conversion_folder():
    setting = CONFIG.get('paths', {}).get('grapher_exchange')
    if setting:
        folder = local_path(setting)
        try:
            if abs(time.time() - (folder/'worker.online').stat().st_mtime) < 90:
                return folder
        except OSError:
            pass
    return None


def build_local_kit(folder, path, *, prefix=""):
    """Package the Windows Script Host builder and the optional PowerShell fallback."""
    instructions = (
        'Создание GPJ в Golden Software Grapher для Windows\r\n\r\n'
        'Распакуйте архив целиком в папку с правом записи.\r\n'
        'На компьютере с Grapher запустите Build-GPJ.cmd. Он использует Windows Script Host.\r\n'
        'После прерывания запустите Resume-GPJ.cmd. Он пропустит уже сохранённые проекты.\r\n'
        'Ход работы и ошибки записываются в Build-GPJ.log.\r\n'
        'Запасной способ запуска через PowerShell — Build-GPJ-PowerShell.cmd.\r\n'
        'Каждый график сохраняется в отдельный GPJ в подпапке Projects.\r\n'
        'Сборщик проверяет повторное открытие без исходных CSV. Существующие файлы сохраняются.\r\n'
        'Если политика Windows запрещает запуск, обратитесь к администратору или используйте BAS.\r\n')
    with zipfile.ZipFile(path, 'w', compression=zipfile.ZIP_DEFLATED) as kit:
        # Only server-validated fields, with all labels encoded as JSON string literals.
        charts = json.loads((folder/'charts.json').read_text(encoding='utf-8'))
        script = Path(__file__).with_name('grapher-local.js').read_text(encoding='ascii')
        script += '\nbuildProjects(' + json.dumps(charts, ensure_ascii=True, allow_nan=False, indent=1) + ');\n'
        kit.writestr(prefix+'Build-GPJ.js', script.replace('\n','\r\n').encode('ascii'))
        for name in ('Build-GPJ.cmd', 'Resume-GPJ.cmd', 'Build-GPJ-PowerShell.cmd', 'grapher-worker.ps1'):
            script = Path(__file__).with_name(name).read_text(encoding='ascii')
            kit.writestr(prefix+name, script.replace('\n','\r\n').encode('ascii'))
        kit.writestr(prefix+'README_RU.txt', instructions.encode('utf-8-sig'))
        kit.write(folder/'charts.json', prefix+'charts.json')
        for data in sorted((folder/'data').glob('curve-*.csv')):
            kit.write(data, prefix+'data/'+data.name)


def download(path, folder, name=None):
    return FileResponse(path, filename=name or path.name,
                        media_type='application/zip' if path.suffix=='.zip' else 'application/octet-stream',
                        background=BackgroundTask(shutil.rmtree, folder, ignore_errors=True))


def response(body):
    requested = body.get('format', 'auto')
    if requested not in ('auto', 'bas', 'gpj', 'gpj-kit'):
        raise HTTPException(422, 'Неизвестный формат экспорта Grapher.')
    exchange = conversion_folder() if requested in ('auto', 'gpj') else None
    if requested == 'gpj' and exchange is None:
        raise HTTPException(503, 'Grapher на сервере недоступен. Можно скачать комплект для Windows.')
    folder = Path(tempfile.mkdtemp(prefix='gpj-', dir=exchange))
    try:
        if requested == 'bas' or (requested == 'auto' and exchange is None):
            figures = valid_charts(body)
            path = write_script(folder, body['kind'], figures, segments)
            return download(path, folder)
        tag = write_inputs(folder, body)
        if requested == 'gpj-kit':
            # Extracting two archives into the same directory must not mix their CSVs.
            path = folder/(body['kind']+'-GPJ-v3-'+tag+'.zip')
            build_local_kit(folder, path, prefix='GPJ-'+tag+'/')
            return download(path, folder)
        (folder/'ready').touch()
        deadline = time.monotonic() + 300
        while time.monotonic() < deadline:
            project = folder/'result.gpj'
            if project.is_file() and project.stat().st_size:
                return download(project, folder, body['kind']+'-'+tag+'.gpj')
            if (folder/'error.txt').is_file():
                raise HTTPException(502, 'Grapher не сохранил проект. Подробности в консоли Windows.')
            time.sleep(.3)
        raise HTTPException(504, 'Истекло время ожидания проекта от Grapher.')
    except BaseException as exc:
        shutil.rmtree(folder, ignore_errors=True)
        if isinstance(exc, (ValueError,TypeError,KeyError,OverflowError,AttributeError)):
            raise HTTPException(422, str(exc)) from exc
        raise
