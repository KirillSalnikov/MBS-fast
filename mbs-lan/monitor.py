"""Independent polling with per-host deadlines and last-good samples."""
import json
import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
from settings import SERVERS
from ssh_transport import remote, root
HOSTS = tuple(SERVERS)
probe = '\n'.join((HERE/f).read_text() for f in (
    'gpu_health.py', 'windows_engine.py', 'lifecycle.py', 'fullauto_progress.py', 'monitor_remote.py'))


class Monitor:
    def __init__(self, folder):
        self.path = folder / 'telemetry.json'
        self.lock = threading.RLock()
        self.pool = ThreadPoolExecutor(max_workers=len(HOSTS))
        self.pending = set()
        try:
            self.data = json.loads(self.path.read_text())
        except (OSError, ValueError):
            self.data = {}
        self.data = {host: d for host, d in self.data.items() if host in HOSTS}
        for item in self.data.values():
            item['online'] = False

    def poll(self, host):
        try:
            with self.lock:
                cached = {j['id']: j['acceptance'] for j in self.data.get(host, {}).get('jobs', [])
                          if j.get('acceptance', {}).get('cache_key')}
                angles = {j['id']: j['live']['angles'] for j in self.data.get(host, {}).get('jobs', [])
                          if j.get('live', {}).get('angles')}
            code = probe.replace('CAMPAIGN_ROOT', root(host)).replace('EXPECTED_HOST', repr(host))
            node = SERVERS[host]
            if node.get("standalone"):
                args=(host,node["cpu_binary"],node["adda_binary"],node["pip_binary"])
                code="expected,binary,adda,pip="+repr(args)+"\n"+(HERE/'node_probe.py').read_text()
            data = json.loads(remote(host, 'cached_acceptance, cached_angles = ' + repr((cached, angles)) + '\n' + code, 18))
            data.update(online=True, last_good=time.time())
        except Exception:
            data = dict(self.data.get(host, {}), online=False)
        with self.lock:
            data.update(host=host, checked=time.time())
            self.data[host] = data
            self.pending.discard(host)
            tmp = self.path.with_suffix('.tmp')
            tmp.write_text(json.dumps(self.data, separators=(',',':')))
            tmp.replace(self.path)

    def refresh(self):
        with self.lock:
            for host in HOSTS:
                if host not in self.pending and time.time()-self.data.get(host,{}).get('checked',0)>4:
                    self.pending.add(host)
                    self.pool.submit(self.poll, host)

    def loop(self):
        while True:
            self.refresh()
            time.sleep(20)

    def snapshot(self):
        with self.lock:
            return [dict(self.data.get(h,{}),host=h,refreshing=h in self.pending) for h in HOSTS]
