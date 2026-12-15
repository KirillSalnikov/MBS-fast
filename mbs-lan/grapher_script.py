"""Generate one offline Golden Software Scripter file with its own worksheets."""
from pathlib import Path
import uuid


TEMPLATE = Path(__file__).with_name('grapher-local.bas')


def label_code(text):
    # Only ASCII hex is emitted into BASIC string literals (including for quotes/newlines).
    data = text.encode('utf-16-be').hex()
    yield 'labelText = ""'
    for i in range(0, len(data), 256):
        yield f'labelText = labelText & Text16("{data[i:i+256]}")'


def caption(text, prop):
    yield from label_code(text)
    yield prop + ' = labelText'


def axis_code(obj, axis):
    yield from caption(axis['title']['text'], obj+'.Title.Text')
    yield f"{obj}.AScale = {2 if axis['type']=='log' else 1}"
    if 'range' in axis:
        lo, hi = axis['range']
        if lo > hi:
            yield obj+'.Descending = True'
            lo, hi = hi, lo
        if axis['type'] == 'log':
            lo, hi = 10.0**lo, 10.0**hi
        yield obj+'.AutoMin = False'
        yield obj+'.AutoMax = False'
        yield f'If {lo} >= {obj}.Max Then {obj}.Max = {hi}'
        yield f'{obj}.Min = {lo}'
        yield f'{obj}.Max = {hi}'


def rgb(color):
    return 'RGB('+','.join(str(int(color[i:i+2],16)) for i in (1,3,5))+')'


def write_script(folder, kind, figures, segments):
    stem = f'{kind}-{uuid.uuid4().hex[:8]}'
    target = folder/(stem+'.bas')
    start, end = TEMPLATE.read_text().replace('EXPORT_NAME',stem).split("' INSERT_CHARTS")
    with target.open('w', encoding='ascii', newline='\r\n') as out:
        out.write(start)
        number = 0
        worksheets = []
        for page, fig in enumerate(figures, 1):
            if page > 1:
                out.write(f'    doc.AddPage "Graph {page}"\n    doc.SetActivePage {page}\n')
            labels = set()
            for key, axis in fig['axes'].items():
                if key == 'yaxis':
                    continue
                first = True
                legend_entries = []
                plot_names = []
                for trace in fig['traces']:
                    if key != 'xaxis'+trace['xaxis'][1:]:
                        continue
                    for rows in segments(trace):
                        worksheets.append(rows)
                        number += 1
                        plot_names.append(trace['name'])
                        panel_index = len(plot_names)
                        out.write(f'    stage = "Page {page}, plot {panel_index}, worksheet {number}"\n')
                        out.write(f'    sheetFile = fs.BuildPath(folder, "{number}.csv")\n')
                        if first:
                            out.write('    Set graph = doc.Shapes.AddLinePlotGraph(sheetFile,1,2)\n')
                            first = False
                        else:
                            out.write('    Set curve = graph.AddLinePlot(sheetFile,1,2)\n')
                        get_curve = '    Set curve = graph.Plots.Item(graph.Plots.Count)\n'
                        out.write(get_curve)
                        if trace['mode'] != 'lines':
                            plot_type = 28 if trace['mode']=='markers' else 29
                            out.write(f'    curve.SetPlotType {plot_type}\n'+get_curve)
                            marker = trace['marker']
                            out.write(f'    curve.Symbol.Color = {rgb(marker["color"])}\n')
                            out.write(f'    curve.Symbol.Size = {marker["size"]/96}\n')
                            out.write('    curve.Symbol.Set = "GSI Default Symbols"\n')
                            out.write(f'    curve.Symbol.Index = {6 if marker["symbol"]=="diamond" else 12}\n')
                        if trace['name'] not in labels:
                            labels.add(trace['name'])
                            legend_entries.append(panel_index)
                        if trace['mode'] != 'markers':
                            line = trace['line']
                            out.write(f'    curve.Line.ForeColor = {rgb(line["color"])}\n')
                            out.write(f'    curve.Line.Width = {line["width"]/96}\n')
                            if line['dash']=='dash':
                                out.write('    curve.Line.Style = "Dash"\n')
                if first:
                    continue
                if legend_entries:
                    out.write(f'    stage = "Page {page}, legend"\n')
                    out.write('    Set sizeLegend = graph.AddLegend(False)\n')
                    for index in legend_entries:
                        out.write(f'    Set curve = graph.Plots.Item({index})\n')
                        out.write('    Call sizeLegend.AddEntry(curve.Name)\n')
                # Bind the legend before assigning names shared by several curves.
                for index, name in enumerate(plot_names, 1):
                    out.write(f'    stage = "Page {page}, name plot {index}"\n')
                    out.write(f'    Set curve = graph.Plots.Item({index})\n')
                    for cmd in caption(name, 'curve.Name'):
                        out.write('    '+cmd+'\n')
                if legend_entries:
                    out.write(f'    stage = "Page {page}, link legend entries"\n')
                    out.write('    For entry = 1 To sizeLegend.EntryCount\n')
                    out.write('        Call sizeLegend.EntryLinked(CInt(entry), True)\n')
                    out.write('    Next entry\n')
                out.write(f'    stage = "Page {page}, axes {key}"\n')
                for cmd in (*axis_code('graph.Axes.Item(1)', axis),
                            *axis_code('graph.Axes.Item(2)', fig['axes']['yaxis']),
                            *caption(fig['title'], 'graph.Title.Text')):
                    out.write('    '+cmd+'\n')
                left, right = axis['domain']
                out.write(f'    graph.Axes.Item(1).Length = {6.5*(right-left)}\n')
                out.write(f'    graph.Left = {0.5+6.5*left}\n    graph.Top = 9.5\n')
        if not worksheets:
            raise ValueError('В выбранном графике нет числовых точек.')
        if len(figures) > 1:
            out.write('    doc.SetActivePage 1\n')
        out.write(end)
        for rows in worksheets:
            out.write("'#worksheet\n")
            for i in range(0,len(rows),12):
                out.write("'|"+';'.join(f'{x},{y}' for x,y in rows[i:i+12])+'\n')
            out.write("'#end\n")
    return target
