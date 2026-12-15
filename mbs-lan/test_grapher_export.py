import asyncio
import zipfile
from fastapi import HTTPException
import csv
import json
import re
import tempfile
import unittest
from unittest.mock import patch
import threading
import time

from pathlib import Path

from grapher_export import write_inputs, response


def axis(label, lo, hi, scale='linear', domain=(0,1)):
    return dict(title=label, type=scale, range=[lo,hi], domain=list(domain))


def series(name, x, y, axis='x', mode='lines'):
    return dict(name=name, x=x, y=y, xaxis=axis, mode=mode, legendgroup=name,
                line=dict(color='#162abc',dash='solid',width=2),marker=dict(color='#000000',size=7,symbol='diamond'))


class GrapherProject(unittest.TestCase):
    def test_two_cones_and_backscatter(self):
        sample=dict(kind='angular',charts=[
            dict(title='M12 </script>',axes=dict(xaxis=axis('θ',0,20,domain=(0,.48)),
                 xaxis2=axis('θ',160,180,domain=(.52,1)),yaxis=axis('M12/M11',-.3,.2)),
                 traces=[series('11,22 PO',[0,20],[0,.02]),series('11,22 GO',[0,20],[.01,.04]),
                         series('11,22 PO',[160,180],[.03,.11],'x2')]),
            dict(title='180°',axes=dict(xaxis=axis('Dmax',0,2,'log'),yaxis=axis('M11',-2,5,'log')),
                 traces=[series('PO',[1,2,None,100],[.01,50,None,100000],mode='markers')])])
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            write_inputs(folder,sample)
            a,b=json.loads((folder/'charts.json').read_text())
            self.assertEqual(a['title'],'M12 </script>')
            self.assertEqual([p['xaxis']['range'] for p in a['panels']],[[0,20],[160,180]])
            self.assertEqual(b['yaxis']['type'],'log')
            lines=b['panels'][0]['series']
            self.assertEqual([p['mode'] for p in lines],['markers']*2)
            with (folder/'data'/lines[1]['file']).open() as stream:
                self.assertEqual(list(csv.reader(stream)),[['X','Y'],['100','100000']])
            with patch('grapher_export.CONFIG',{'paths':{'grapher_exchange':tmp}}):
                offline=response(sample)
                self.assertTrue(offline.filename.endswith('.bas'))
                basic=offline.path.read_text('ascii')
                self.assertIn(offline.filename,basic)
                self.assertIn('doc.SaveAs target, 2',basic)
                self.assertIn('doc.SaveAs target, 2\n    doc.Activate',basic)
                self.assertNotIn('doc.Close',basic)
                self.assertNotIn('app.Quit',basic)
                self.assertNotIn('Documents.Open(target)',basic)
                self.assertIn('doc.AddPage "Graph 2"',basic)
                self.assertIn("'|100,100000", basic)
                self.assertEqual(basic.count("\n'#worksheet\n"),5)
                self.assertEqual(basic.count('Call sizeLegend.AddEntry(curve.Name)'),3)
                plot_names = re.findall(r'Text16\("([0-9a-f]+)"\)\n    curve.Name = labelText', basic)
                self.assertEqual([bytes.fromhex(n).decode('utf-16-be') for n in plot_names],
                                 ['11,22 PO','11,22 GO','11,22 PO','PO','PO'])
                self.assertNotIn('EntryName(', basic)
                self.assertEqual(basic.count('For entry = 1 To sizeLegend.EntryCount'),2)
                self.assertEqual(basic.count('Call sizeLegend.EntryLinked(CInt(entry), True)'),2)
                self.assertIn('curve.Symbol.Index = 6', basic)
                self.assertNotIn('AddLegend True',basic)
                self.assertNotIn('M12 </script>', basic)
                asyncio.run(offline.background())
                (folder/'worker.online').touch()
                def simulate_handoff():
                    for _ in range(100):
                        for ready in folder.glob('gpj-*/ready'):
                            (ready.parent/'result.gpj').write_bytes(b'transport-test')
                            return
                        time.sleep(.02)
                worker=threading.Thread(target=simulate_handoff)
                worker.start()
                result=response(sample)
                worker.join()
                self.assertRegex(result.filename,r'^angular-2-graphs-[0-9a-f]{12}\.gpj$')
                self.assertEqual(result.path.read_bytes(),b'transport-test')
                asyncio.run(result.background())
                self.assertFalse(result.path.exists())

    def test_format_selection_and_windows_kit(self):
        chart = dict(title='θ <script>', axes=dict(xaxis=axis('θ',0,180),yaxis=axis('M11',1,10)),
                     traces=[series('Дроксталлы',[0,180],[10,1])])
        body = dict(kind='angular',charts=[chart, chart])
        with patch('grapher_export.conversion_folder',return_value=None):
            with self.assertRaises(HTTPException) as unavailable:
                response(dict(body,format='gpj'))
            self.assertEqual(unavailable.exception.status_code,503)
            with self.assertRaises(HTTPException) as unknown:
                response(dict(body,format='bad'))
            self.assertEqual(unknown.exception.status_code,422)
        with patch('grapher_export.conversion_folder',side_effect=AssertionError):
            for fmt,ext in [('bas','.bas'),('gpj-kit','.zip')]:
                result=response(dict(body,format=fmt))
                try:
                    self.assertTrue(result.filename.endswith(ext))
                    if fmt=='gpj-kit':
                        self.assertRegex(result.filename,r'^angular-GPJ-v3-2-graphs-[0-9a-f]{12}\.zip$')
                        with zipfile.ZipFile(result.path) as kit:
                            root=kit.namelist()[0].split('/')[0]+'/'
                            self.assertTrue(all(path.startswith(root) for path in kit.namelist()))
                            def read(name):
                                return kit.read(root+name)
                            self.assertIsNone(kit.testzip())
                            self.assertIn(b'cscript.exe',read('Build-GPJ.cmd'))
                            self.assertIn(b'/resume',read('Resume-GPJ.cmd'))
                            self.assertIn(b'-LocalBuild',read('Build-GPJ-PowerShell.cmd'))
                            script=read('Build-GPJ.js').decode('ascii')
                            self.assertIn('Build-GPJ.log',script)
                            self.assertNotIn('AddPage',script)
                            self.assertEqual(json.loads(script.rsplit('\nbuildProjects(',1)[1].strip()[:-2]),
                                             json.loads(read('charts.json')))
                            self.assertNotIn(b'<script>',read('grapher-worker.ps1'))
                            self.assertNotIn(root+'inputs.zip',kit.namelist())
                            self.assertNotIn(b'Add-Type',read('grapher-worker.ps1'))
                            self.assertNotIn(b'IO.Compression',read('grapher-worker.ps1'))
                            charts=json.loads(read('charts.json'))
                            self.assertEqual([x['title'] for x in charts],[chart['title']]*2)
                            self.assertEqual(len({c['projectName'] for c in charts}),2)
                            for item in charts:
                                name=item['panels'][0]['series'][0]['file']
                                self.assertEqual(read('data/'+name).splitlines(),[b'X,Y',b'0,10',b'180,1'])
                finally:
                    asyncio.run(result.background())
                self.assertFalse(result.path.exists())

    def test_repeated_downloads_keep_separate_projects_and_worksheets(self):
        downloads=set()
        projects=set()
        with tempfile.TemporaryDirectory() as work:
            for y in [7,11,11]:
                chart=dict(title='same title',fileLabel='ADDA_droxtal_532nm_M11',
                           axes=dict(xaxis=axis('θ',0,180),yaxis=axis('M11',1,20)),
                           traces=[series('ka=1',[0,180],[5,y])])
                result=response(dict(format='gpj-kit',kind='angular',charts=[chart]))
                try:
                    downloads.add(result.filename)
                    with zipfile.ZipFile(result.path) as kit:
                        kit.extractall(work)
                finally:
                    asyncio.run(result.background())
            self.assertEqual(len(downloads),3)
            values=[]
            for root in Path(work).iterdir():
                spec=json.loads((root/'charts.json').read_text(encoding='utf-8'))[0]
                self.assertRegex(spec['projectName'],r'^01_ADDA_droxtal_532nm_M11_[0-9a-f]{12}$')
                projects.add(spec['projectName'])
                table=spec['panels'][0]['series'][0]['file']
                values.append((root/'data'/table).read_text().splitlines()[-1])
            self.assertEqual(len(projects),3)
            self.assertCountEqual(values,['180,7','180,11','180,11'])

    def test_empty_and_mismatched_arrays(self):
        t=series('M11',[0,180],[1])
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                write_inputs(Path(tmp),dict(kind='angular',charts=[
                    dict(title='M11',axes=dict(xaxis=axis('θ',0,180),yaxis=axis('M11',1,10)),traces=[t])]))


if __name__=='__main__':
    unittest.main()
