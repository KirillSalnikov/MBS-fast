import csv
import json
import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from fastapi import HTTPException
import matrices
import selection_export as export


class SeriesExportTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.dest = Path(self.temp.name)/'series.tsv'
        self.entries = {}
        for name, method, last in [('forward','PO',20),('back','PO',180),('reference','GO',180)]:
            f = self.dest.parent/(name + ('.csv' if method=='GO' else '.dat'))
            keys = ('M11','M22') if method=='GO' else matrices.ELEMENTS
            header = ['theta','2pi*dcos',*keys]
            delimiter = ',' if method=='GO' else ' '
            lines = [header,*[[angle,1,*range(1,len(keys)+1)] for angle in (0,last)]]
            f.write_text('\n'.join(delimiter.join(map(str,line)) for line in lines)+'\n')
            self.entries[name] = matrices._entry(f,name,'bullet',5 if name=='forward' else 10,.532,0,last,
                'reference' if method=='GO' else 'final',None,'test',method=method)
        self.filters=[dict(method=method,shape='bullet',wave=.532) for method in ['GO','PO']]
        self.catalog=lambda:[e.info for e in self.entries.values()]

    def build(self, kind, **selection):
        with patch.object(matrices,'_index',return_value=self.entries):
            export.series_table(self,dict(kind=kind,**(selection or {'series':self.filters})),self.dest)
        with self.dest.open() as stream:
            return list(csv.DictReader(stream,delimiter='\t'))

    def test_complete_table_has_all_sizes_angles_and_elements(self):
        rows=self.build('all',ids=['reference','forward','back'])
        self.assertEqual(len(rows),6)
        self.assertEqual([float(r['size_um']) for r in rows],[5]*2+[10]*4)
        self.assertEqual({r['id'] for r in rows},{'reference','forward','back'})
        self.assertEqual([r['theta_deg'] for r in rows if r['id']=='forward'],['0.0','20.0'])
        go=next(r for r in rows if r['method']=='GO')
        self.assertEqual((go['M12'],go['M22']),('','2.0'))
        self.assertEqual(rows[0]['M44'],'16.0')

    def test_backward_subset_and_empty_backward_selection(self):
        rows=self.build('back',ids=['forward','back'])
        self.assertEqual([(r['id'],r['theta_deg']) for r in rows],[('back','180.0')])
        with self.assertRaises(HTTPException) as error:self.build('back',ids=['forward'])
        self.assertEqual(error.exception.status_code,404)

    def test_selected_angles_and_missing_id(self):
        rows=self.build('all',ids=['forward','reference','forward'],intervals={'PO':[[20,20]],'GO':[[180,180]]})
        self.assertEqual([(r['id'],r['theta_deg']) for r in rows],[('forward','20.0'),('reference','180.0')])
        with self.assertRaises(HTTPException) as error:self.build('all',ids=['forward','missing'])
        self.assertEqual(error.exception.status_code,409)
        with self.assertRaises(ValueError):self.build('all',ids=[])

    def test_fullauto_provenance(self):
        active = {'launch': {'arguments': ['--fullauto', '.02', '--output', '/runs/column']}}
        recovered = {'reconstruction': {'host': 'gpu-example'}, 'verified_sampling_representatives':
                     {'representatives': [{'folder': '/runs/column/jobs/a1'}]}}
        def included(*segments):
            return matrices.fullauto_archive_parameters({'segments': [{'parameters': s} for s in segments]})
        self.assertTrue(included(active, recovered))
        self.assertFalse(included(recovered))
        self.assertFalse(included(active, {'command': ['--oldauto', '2']}))
        self.assertFalse(matrices.fullauto_archive_parameters({'command': ['--oldauto', '2', '--output', 'fullauto']}))

    def test_accepted_matrix_source_and_checksum(self):
        from dispatch_remote import matrix
        root=self.dest.parent/'campaign'; key='rosette1'
        output=root/'results'/key
        folder=output/'operator_accepted_6pct';folder.mkdir(parents=True)
        dat=folder/'mueller_fullauto.dat'
        fields=['ScAngle','2pi*dcos',*matrices.ELEMENTS]
        dat.write_text(' '.join(fields)+'\n'+'\n'.join(' '.join([str(deg),*['1']*17]) for deg in [0,180])+'\n')
        integral=folder/'mueller_fullauto_integrals.tsv';integral.write_text('Cext\n1\n')
        a={'status':'converged','acceptance_kind':'user_threshold_override','round':5,'requested_threshold':.06,
           'observed_error':.05,'job':key,'matrix':str(dat),'matrix_sha256':hashlib.sha256(dat.read_bytes()).hexdigest(),
           'integrals':str(integral),'integrals_sha256':hashlib.sha256(integral.read_bytes()).hexdigest(),
           'full_rows':2,'theta_range':[0,180]}
        receipt=output/'user_acceptance.json';receipt.write_text(json.dumps(a))
        record={'state':'converged','acceptance_kind':'user_threshold_override','operator_acceptance_file':str(receipt),
                'accepted_threshold':.06,'accepted_error95':.05,'accepted_round':5,'output':str(output),'matrix':str(dat)}
        (root/'status.json').write_text(json.dumps({'jobs':{key:record}}))
        (root/'jobs.json').write_text(json.dumps({'jobs':[{'id':key}]}))
        m=matrix(root,key,False)
        self.assertEqual((m['kind'],m['round'],m['source'],m['grid']['rows']),('final',5,str(dat),2))
        a['matrix_sha256']='0'*64;receipt.write_text(json.dumps(a))
        with self.assertRaisesRegex(ValueError,'receipt'):
            matrix(root,key,False)
