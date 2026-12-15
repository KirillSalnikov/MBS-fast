"""Use spare physical cores for scheduled PO rosettes on a two-job GPU."""
from pathlib import Path
import os


def cores(cpus):
    return {Path('/sys/devices/system/cpu/cpu{}/topology/thread_siblings_list'.format(cpu)).read_text().strip()
            for cpu in cpus}


def available(slot, records):
    used = {cpu for record in records if record.get('state') == 'running' for cpu in record['cpus']}
    return cores(slot['cpus']).isdisjoint(cores(used))


def wide_slot(config, slot, job, records):
    args = job['arguments']
    if (slot['threads'] != 4 or job.get('lan_refinement') or '--rosette-joined' not in args
            or any(flag in args for flag in ('--threads', '--po-prepare-threads',
                    '--fullauto-dispatch-threads', '--analytic-mean-threads'))):
        return slot
    env = config['environment']
    mem = next(int(line.split()[1]) // 1024 for line in Path('/proc/meminfo').read_text().splitlines()
               if line.startswith('MemAvailable:'))
    if mem < int(env['MBS_HOST_MEM_RESERVE_MB']) + 2 * int(env['MBS_HOST_MEM_BUDGET_MB']):
        return slot
    allowed = os.sched_getaffinity(0)
    records = list(records)
    for extra in config['slots']:
        if extra['gpu'] != slot['gpu'] or extra['lane'] == slot['lane'] or extra.get('trial_job'):
            continue
        cpus = list(slot['cpus']) + list(extra['cpus'])
        if len(cpus) != 8 or not set(cpus) <= allowed or len(cores(cpus)) != 8:
            continue
        candidate = dict(slot, cpus=sorted(cpus), threads=8)
        if available(candidate, records):
            return candidate
    return slot
