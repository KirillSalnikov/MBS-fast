"""Export already accepted tiles from an earlier depth in a read-only R5 backup.

Requires checksums.json mapping each relative file name to its SHA-256. There is
no orientation-prefix conversion and no output matrix. The destination contains
an explicitly labelled derived index, validated by the R6 native importer. Only
this fresh export, never the running source directory, may be used for import.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

R5 = '26c844a49777df5b6f0e0dcb50fa2043a9cc1a7a'
FEM = 'ffbc03e4f4fdc89fae5bc7d5e0764cee18d113b1'
SCHEMA = 'fem-prism-direct-3'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fnv(data):
    value = 14695981039346656037
    for byte in data:
        value = (value ^ byte) * 1099511628211 & 0xffffffffffffffff
    return '%016x' % value


def export(source, output, binary):
    source, output = source.resolve(), output.absolute()
    require(source.is_dir() and not output.is_symlink() and not output.exists()
            and source != output.resolve() and source not in output.resolve().parents,
            'supply a snapshot and a separate unused destination')
    verified = {}
    manifest = json.loads((source/'checksums.json').read_bytes())

    def checked(name):
        p = source/name
        require(p.resolve() == p and p.is_file() and 0 < p.stat().st_size <= 64*1024**2,
                'missing, linked or oversized input: ' + name)
        data = p.read_bytes()
        verified[name] = sha(data)
        require(verified[name] == manifest[name], 'snapshot mismatch: ' + name)
        return data

    launch = checked('prism_launch.json')
    spec = json.loads(launch)
    info = json.loads(checked('fullauto_status.json'))
    require(spec['mbs_revision'] == info['mbs_revision'] == R5 and
            spec['fem_revision'] == info['fem_revision'] == FEM and spec['scheme'] == SCHEMA,
            'unsupported version')
    require(info['status'] in ('evaluating','depth_unresolved','stopped','unresolved')
            and info['target_depth'] == info['depth_max'] == 28 and
            info['theta_range'][1] == 180 and info['automatic_depth'] and
            info['checkpoint'] and not info['resumed'], 'expected an unbroken R5 rear-cone job')
    args = list(spec['argv'])
    require('--checkpoint' in args and '--prism-fem' in args and '--output' in args
            and not {'--prism-import-tiles','--theta-grid-file','--prism-tile'} & set(args),
            'only automatic 2048-angle tiles are supported')
    old = checked('work/prism_fem_checkpoint')
    fields = old.decode('ascii').split()
    require(len(fields) == 12 and fields[0] == SCHEMA and fields[1] ==
            info['configuration_fnv1a64'] == spec['configuration_fnv1a64'] and
            fields[2] == '28' and old == (' '.join(fields) + '\n').encode()
            and fnv(' '.join(fields[:-1]).encode()) == fields[-1], 'bad source index')
    history = checked('fullauto_history.jsonl').splitlines()
    stamp = None
    depth = 26
    steps, total, traced, rounds, elapsed = [], 0, 0, 0, 0.
    last, ended = 0, False
    for line in history:
        event = json.loads(line)
        require(event['controller_pid'] == info['controller_pid'], 'multiple attempts')
        data = event['data']
        if event['event'] == 'pole_six_step' and data['depth'] == depth:
            require(stamp is None and data['lower'] == depth-6 and data['theta_deg']==180,
                    'bad depth diagnostic')
            stamp = data
        elif event['event'] == 'round_decision':
            last += 1
            require(data['round']==last, 'incomplete round history')
            if data['target_depth'] == 28:
                ended = True
                if data['round_pass']:
                    traced += data['traced']
            else:
                require(stamp and not ended and data['target_depth']==depth and
                        data['theta_index_range']==[total,total+2047], 'non-contiguous prefix')
                if data['round_pass']:
                    require(data['remaining_in_tile']==0 and data['statistics_pass'] and
                            data['depth_pass'] and 0 <= data['paired_depth95'] <= info['depth_budget']
                            and 0 <= data['estimated95'] <= info['statistical_budget']
                            and data['combined_error95'] <= info['epsilon'] and
                            data['phi'] == info['phi'] and data['traced'] > 0, 'unresolved tile')
                    rounds, elapsed = last, event['elapsed_seconds']
                    traced += data['traced']
                    steps.append((total, rounds, traced))
                    total += 2048
            if last == int(fields[4]):
                break
    require(ended and steps and 0 < total < info['requested_theta'] and
            last == int(fields[4]) and traced == int(fields[6]) and
            0 < elapsed < float(fields[5]) and math.isfinite(float(fields[7])),
            'inconsistent launch, timing or trace totals')
    entry = steps[-1]
    result = dict(kind='reindexed-verified-tiles-v1', source_revision=R5, source_depth=28,
                  exported_depth=depth, tiles=len(steps), completed_rows=total,
                  elapsed_through_last_accepted_round=elapsed, rounds=rounds,
                  traced=entry[2], lineage=verified)
    index = ' '.join(fields[:2] + [str(z) for z in (
        depth,total,rounds,elapsed,entry[2],fields[7],stamp['samples_per_seed'],
        stamp['change'],stamp['upper95'])]).encode()
    with tempfile.TemporaryDirectory(dir=str(output.parent)) as tmp:
        tmp = Path(tmp)
        stage, probe = tmp/'source', tmp/'probe'
        (stage/'work').mkdir(parents=True)
        (stage/'prism_launch.json').write_bytes(launch)
        (stage/'work/prism_fem_checkpoint').write_bytes(index+b' '+fnv(index).encode()+b'\n')
        names = ['work/tile-%d-%d.bin' % (depth, step[0]) for step in steps]
        for name in names:
            (stage/name).write_bytes(checked(name))
        # Restore must reach the round bound without tracing anything. This also
        # validates every angle, optical signature, dyadic count, bound and PSD
        # in the actual native reader that will be used to continue the job.
        args[args.index('--output')+1] = str(probe)
        if '--fullauto-max-rounds' in args:
            args[args.index('--fullauto-max-rounds')+1] = str(rounds)
        else:
            args.extend(['--fullauto-max-rounds', str(rounds)])
        args.extend(['--prism-import-tiles',str(stage)])
        check = subprocess.run([str(binary.resolve())]+args, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, timeout=60, cwd=tmp)
        require(check.returncode == 3, 'native importer rejected archive: '+
                check.stdout[-230:].decode('utf-8','replace'))
        native = json.loads((probe/'fullauto_status.json').read_bytes())
        require(native['status']=='unresolved' and native['round']==rounds and
                native['accepted_theta']==native['imported_theta']==total and
                native['target_depth']==native['imported_depth']==depth and
                native['imported_revision']==R5 and native['traced']==entry[2] and
                not (probe/'mueller_fullauto.dat').exists(), 'unexpected native validation result')
        for name in names:
            require(sha((probe/name).read_bytes())==verified[name],'changed record '+name)
        result['validator_revision'] = native['mbs_revision']
        result['export_index_sha256'] = sha((stage/'work/prism_fem_checkpoint').read_bytes())
        (stage/'reindexed.json').write_text(json.dumps(result, indent=2)+'\n')
        require(not os.path.lexists(str(output)), 'destination appeared during export')
        stage.rename(output)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('snapshot','output','binary'):
        parser.add_argument(key, type=Path)
    p = parser.parse_args()
    print(json.dumps(export(p.snapshot,p.output,p.binary),indent=2))
