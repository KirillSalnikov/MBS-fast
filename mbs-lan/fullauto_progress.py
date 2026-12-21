"""Small read-only FullAuto progress summary, also executed on Python 3.6 hosts."""
import csv
import json
import math
import os
import re
from pathlib import Path


def _live_number(value):
    return type(value) in (float, int) and math.isfinite(value)


def _live_json(path):
    try:
        if path.is_symlink() or not path.is_file():
            return {}, None
        with path.open('rb') as f:
            stamp = os.fstat(f.fileno()).st_mtime
            data = f.read(256 * 1024 + 1)
        if len(data) <= 256 * 1024:
            obj = json.loads(data)
            if isinstance(obj, dict):
                return obj, stamp
    except (ValueError, OSError):
        pass
    return {}, None


def _accuracy_path(output, marker):
    folder = Path(str(marker.get('snapshot_folder', '')))
    if (folder.parent not in (output/'public_snapshots', output/'round_snapshots')
            or not re.fullmatch(r'[A-Za-z0-9_-]{1,100}', folder.name)):
        return None
    return folder / 'parameters_accuracy.csv'


def _ratio_angles(output, marker, cached):
    """Count only rows with both an unresolved M11 denominator and a flagged ratio."""
    path = _accuracy_path(output, marker)
    if path is None:
        return None
    try:
        if (path.resolve() != path or not path.is_file() or path.stat().st_size > 24 * 1024 * 1024):
            return None
        with path.open(encoding='utf-8', newline='') as f:
            st = os.fstat(f.fileno())
            key = [path.parent.name, marker['round'], st.st_mtime_ns, st.st_size]
            if cached and cached.get('key') == key:
                return cached
            rows = csv.reader(f)
            fields = next(rows)
            m = fields.index('estimated95_M11_scaled_M11')
            theta = fields.index('theta_deg')
            ratios = [i for i, name in enumerate(fields) if re.fullmatch('estimated95_M[1-4][1-4]_over_M11', name)]
            if not ratios:
                return None
            total = count = 0
            peak = angle = None
            for row in rows:
                if len(row) != len(fields):
                    return None
                total += 1
                width = float(row[m])
                if not 1 <= width < 1e99 or not any(float(row[i]) >= 1e99 for i in ratios):
                    continue
                count += 1
                if peak is None or width > peak:
                    peak, angle = width, float(row[theta])
            if count and 0 <= angle <= 180:
                return dict(key=key, total=total, count=count, peak=peak, theta=angle)
    except (OSError, ValueError, StopIteration, RuntimeError, csv.Error):
        pass
    return None


def fullauto_live(output, status, cached=None):
    """Keep the live phase, published estimate and depth pilot separate."""
    work, stamp = _live_json(output/'execution_progress.json')
    if status.get('controller_pid') and work.get('controller_pid') not in (None, status['controller_pid']):
        work, stamp = {}, None
    result = {}
    if isinstance(work.get('phase'), str):
        result.update(phase=work['phase'][:64], updated=stamp)
        for key, name in [('phase_native_blocks_committed','blocks'),('phase_elapsed_seconds','elapsed'),
                          ('round','round')]:
            if _live_number(work.get(key)):
                result[name] = work[key]
    marker, published = _live_json(output/'intermediate_current.json')
    if type(marker.get('round')) is int and marker.get('phase') != 'depth_selection':
        result.update(matrix_round=marker['round'], published=published)
        for k in ('angular_sampling_pass','all_level_prefix_pass','numerical_round_passed'):
            if type(marker.get(k)) is bool:
                result[k] = marker[k]
        for k in ('pass_streak','required_stable_passes'):
            if type(marker.get(k)) is int:
                result[k] = marker[k]
        if _live_number(marker.get('combined_output95')):
            result['matrix_error'] = marker['combined_output95']
    error = status.get('combined_error95')
    ratio = status.get('max_pointwise_ratio95')
    if _live_number(error) and error >= 1e99:
        if _live_number(ratio) and ratio >= 1e99:
            result['unbounded_ratio'] = True
        if result.get('matrix_error', 0) >= 1e99:
            counts = _ratio_angles(output, marker, cached)
            if counts:
                result.update(angles=counts, unbounded_ratio=True)
    pilot, _ = _live_json(output/'depth_selection.json')
    if (pilot.get('automatic') and pilot.get('target_depth') == status.get('target_depth')
            and type(pilot.get('pilot_passed')) is bool):
        result['depth_passed'] = pilot['pilot_passed']
        for k in ('budget','comparison_depth','reference_depth','reference_upper95'):
            if _live_number(pilot.get(k)):
                result[k] = pilot[k]
        if pilot.get('reference_failed'):
            result['reference_failed'] = True
    return result


def checkpoint_phase(record, request):
    """Distinguish a scheduled restore from evidence written by this invocation."""
    if record.get('state') == 'queued' and record.get('restore_attempt'):
        return 'queued'
    if (record.get('state') != 'running' or not record.get('output')
            or not record.get('pid') or not record.get('started')
            or '--checkpoint' not in (record.get('command') or [])):
        return None
    output = Path(record['output'])
    requested = (request.get('action') == 'resume' and request.get('token')
                 and request['token'] == record.get('lifecycle_ack') and not record.get('lifecycle_error'))
    # Restoring a checkpoint can re-create old progress files with new mtimes.
    work, stamp = _live_json(output / 'execution_progress.json')
    if not stamp or stamp < record['started'] or work.get('controller_pid') != record['pid']:
        return 'loading' if requested else None
    storage, stamp = _live_json(output / 'fullauto_storage.json')
    if stamp and stamp >= record['started']:
        for key in ('restore_reflink_payload_bytes', 'restore_backed_bytes'):
            if _live_number(storage.get(key)) and storage[key] > 0:
                return 'restored'
    return 'requested' if requested else None
