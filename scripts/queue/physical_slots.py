"""Move a running SMT trial into an available primary slot on the same GPU."""
import os
import time
from pathlib import Path


def slot_id(slot):
    return '{}_{}'.format(slot['gpu'], slot['lane'])


def physical(cpu):
    path = '/sys/devices/system/cpu/cpu{}/topology/thread_siblings_list'.format(cpu)
    return Path(path).read_text().strip()


def free_primary(slots, source, record, occupied, topology=physical):
    """Keep the thread count, physical GPU and any explicitly reserved lanes."""
    busy = {topology(cpu) for key, row in occupied.items() if key != source
            for cpu in row['cpus']}
    for slot in slots:
        if (slot_id(slot) in occupied or slot['gpu'] != record['gpu']
                or slot.get('trial_job') or slot.get('retry_only')
                or slot['threads'] != record['threads']):
            continue
        cores = {topology(cpu) for cpu in slot['cpus']}
        if len(cores) == record['threads'] and cores.isdisjoint(busy):
            return slot
    return None


def threads(pid):
    remaining = [pid]
    seen = set()
    while remaining:
        process = remaining.pop()
        if process in seen:
            continue
        seen.add(process)
        for task in Path('/proc', str(process), 'task').glob('[0-9]*'):
            try:
                remaining.extend(map(int, (task/'children').read_text().split()))
                start = (task/'stat').read_text().rsplit(')', 1)[1].split()[19]
                yield int(task.name), start
            except FileNotFoundError:
                continue


def move_tree(record, dest):
    """Rebind parents first, preserve pinned thread subsets and handle new children."""
    pid = int(record['pid'])
    if Path('/proc/sys/kernel/random/boot_id').read_text().strip() != record['boot_id']:
        raise ValueError('host rebooted')
    if Path('/proc', str(pid), 'stat').read_text().rsplit(')', 1)[1].split()[19] != record['process_start']:
        raise ValueError('controller PID changed')
    old = set(record['cpus'])
    new = set(dest)
    if old & new:
        raise ValueError('migration requires disjoint logical CPUs')
    remap = dict(zip(record['cpus'], dest))
    rollback = dict(zip(dest, record['cpus']))
    try:
        for attempt in range(5):
            moved = 0
            for tid, _ in threads(pid):
                try:
                    mask = os.sched_getaffinity(tid)
                    if mask <= new:
                        continue
                    if not mask <= old:
                        raise ValueError('unexpected affinity of thread {}'.format(tid))
                    os.sched_setaffinity(tid, {remap[cpu] for cpu in mask})
                    moved += 1
                except ProcessLookupError:
                    continue
            if not moved and os.sched_getaffinity(pid) <= new:
                return
        raise RuntimeError('thread assignments did not stabilize')
    except (OSError, RuntimeError, ValueError):
        # Also undo masks inherited by workers that were born during the move.
        for tid, _ in threads(pid):
            try:
                mask = os.sched_getaffinity(tid)
                if mask <= new:
                    os.sched_setaffinity(tid, {rollback[cpu] for cpu in mask})
            except ProcessLookupError:
                continue
        raise


def promote(slots, active, state):
    for trial in slots:
        source = slot_id(trial)
        if not trial.get('trial_job') or source not in active:
            continue
        process, job, _, _ = active[source]
        if process.poll() is not None:
            continue
        record = state['jobs'][job['id']]
        occupied = {key: state['jobs'][entry[1]['id']] for key, entry in active.items()}
        try:
            target = free_primary(slots, source, record, occupied)
            if target is None:
                continue
            move_tree(record, target['cpus'])
        except (OSError, ValueError, RuntimeError) as exc:
            record['cpu_placement_error'] = str(exc)
            continue
        active[slot_id(target)] = active.pop(source)
        record['cpu_placement'] = dict(previous_slot=source, previous_cpus=record['cpus'],
                                       moved_unix=time.time(), policy='free_physical_cores')
        record.update(slot=slot_id(target), cpus=list(target['cpus']))
        record.pop('cpu_placement_error', None)
        return True
    return False
