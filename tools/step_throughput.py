"""Read completed optimizer checkpoints and rank-zero sampling progress while a job runs."""
import argparse
import json
import math
from pathlib import Path
from statistics import median

try:
    from .pbc_protocol import checkpoint
except ImportError:
    from pbc_protocol import checkpoint


def rows(path):
    if not path.exists():
        return []
    with path.open() as stream:
        return [line.split() for line in stream if line.endswith('\n') and line.strip()
                and not line.lstrip().startswith('#')]


def summarize(directory):
    run = json.loads((directory / 'run.json').read_text())
    settings = run['settings']
    method = settings['PBC_METHOD']
    if method not in ('gradient', 'sr') or settings.get('PBC_STEP_TIMING', '').lower() != 'true':
        raise ValueError('Requires a gradient or SR run with PBC_STEP_TIMING=true')
    ranks = int(run['command'][run['command'].index('-n') + 1])
    planned = int(settings['PBC_STEPS'])
    samples = int(settings['PBC_SAMPLES'])
    elapsed = []
    for row in rows(directory / 'step_timing.dat'):
        step = int(row[0])
        seconds = list(map(float, row[1:]))
        if (step != len(elapsed) + 1 or step > planned or len(seconds) != 7
                or not all(math.isfinite(s) and s >= 0 for s in seconds)):
            raise ValueError('Invalid checkpoint time at update {}'.format(step))
        tensor = directory / checkpoint(method, step)
        if not tensor.is_file() or not tensor.stat().st_size:
            raise ValueError('Missing closed tensor checkpoint {}'.format(tensor))
        elapsed.append(seconds[0])
    result = dict(method=method, lattice_size=run['build']['lattice_size'], ranks=ranks,
                  samples_per_rank=samples, global_samples_per_state=ranks*samples,
                  planned_updates=planned, completed_updates=len(elapsed),
                  checkpoint_seconds=elapsed, steady_median_seconds=median(elapsed[1:]) if len(elapsed)>1 else None,
                  returncode=run.get('returncode'), launch_wall_seconds=run.get('wall_seconds'))
    progress = rows(directory / 'sample_progress.dat')
    if progress:
        state, done, goal, seconds = progress[-1]
        result['last_rank0_sample'] = dict(state=int(state), done=int(done), planned=int(goal),
                                           seconds_since_checkpoint=float(seconds))
    if run.get('returncode') == 0 and len(elapsed) != planned:
        raise ValueError('Successful run lacks timing records for every planned update')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run_directory', type=Path)
    print(json.dumps(summarize(parser.parse_args().run_directory), indent=2))
