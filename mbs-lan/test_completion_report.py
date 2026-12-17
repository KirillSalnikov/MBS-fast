import unittest

from completion_report import report


class CompletionReportTest(unittest.TestCase):
    def test_two_cones_and_a_live_task(self):
        particle = dict(shape='bullet_rosette', wave=0.532, size=562.3, mode='coherent')
        front = dict(particle, id='front', state='converged', angles=[0, 25], finished=90000)
        rear = dict(particle, id='rear', state='running', angles=[150, 180])
        catalog = [dict(particle, id='archive', job='front', state='final', theta_min=0, theta_max=25),
                   dict(particle, id='round', job='rear', state='intermediate', finished=99000)]
        hosts = [dict(online=True, jobs=[front, rear, dict(rear, id='other', size=891.3)]),
                 dict(online=False, jobs=[dict(rear, id='stale')])]
        stats = report(hosts, catalog, 'day', now=100000)
        self.assertEqual(stats['tasks'], 1)
        cell, = stats['cells']
        self.assertEqual(cell['completed'], [dict(angles=[0, 25], mode='coherent', count=1, sizes=[562.3])])
        self.assertEqual(cell['running'], [dict(angles=[150, 180], mode='coherent', count=1, sizes=[562.3])])
        rear.update(state='converged', finished=95000)
        both = report(hosts, catalog, 'day', now=100000)['cells'][0]
        self.assertEqual((both['count'], both['sizes'], both['running']), (2, [562.3], []))
        self.assertEqual([x['angles'] for x in both['completed']], [[0, 25], [150, 180]])

    def test_archive_uses_exact_bounds_and_true_finish_time(self):
        row = dict(shape='column', wave='0.532', size='100', state='archived',
                   angles='167–168°', theta_min=167.1, theta_max=167.4)
        catalog = [dict(row, id='x', finished=98000), dict(row, id='old', finished=10),
                   dict(row, id='y', theta_min=None), dict(row, id='z', method='ADDA', finished=98000)]
        day = report([], catalog, 'day', now=100000)
        self.assertEqual((day['tasks'], day['undated']), (1, 1))
        self.assertEqual(day['cells'][0]['completed'][0]['angles'], [167.1, 167.4])
        summary = report([], catalog, 'all', now=100000)
        self.assertEqual(summary['tasks'], 3)
        self.assertIsNone(summary['cells'][0]['completed'][1]['angles'])
