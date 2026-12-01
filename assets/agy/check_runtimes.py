"""Check Python → MATLAB → R → Python with a small, temporary CSV fixture."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


def executable(name, variable):
    override = os.environ.get(variable)
    if override:
        path = Path(override)
        if not path.is_absolute() or not path.is_file() or not os.access(path, os.X_OK):
            raise ValueError(f'{variable} must be an absolute executable path: {override}')
        return str(path)
    path = shutil.which(name)
    if path is None:
        raise ValueError(f'{name} not found on PATH. Add its bin folder or set {variable}.')
    return str(Path(path).absolute())


def run(label, command, directory, env):
    print(f'{label}: {command[0]}', flush=True)
    try:
        subprocess.run(command, cwd=directory, env=env, check=True, timeout=90)
    except subprocess.TimeoutExpired as error:
        raise RuntimeError(f'{label} did not finish within 90 seconds.') from error
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f'{label} exited with status {error.returncode}. See its output above.') from error


def main():
    here = Path(__file__).resolve().parent
    matlab = executable('matlab', 'TOGGLE_MATLAB')
    rscript = executable('Rscript', 'TOGGLE_RSCRIPT')
    print(f'Python {sys.version.split()[0]}: {sys.executable}', flush=True)

    with TemporaryDirectory(prefix='toggle-agy-') as directory:
        work = Path(directory)
        env = {**os.environ, 'TOGGLE_AGY_WORK': str(work)}
        with (work / 'input.csv').open('w', encoding='utf-8', newline='') as handle:
            csv.writer(handle).writerows([['value'], [1], [2], [3]])

        # A fixed MATLAB expression reads the workspace path from the environment.
        # No user-provided paths are interpolated into executable MATLAB code.
        env['TOGGLE_AGY_SCRIPTS'] = str(here)
        switches = ['-wait'] if sys.platform == 'win32' else []
        run('MATLAB', [matlab, *switches, '-batch', "addpath(getenv('TOGGLE_AGY_SCRIPTS')); toggle_agy_smoke"], work, env)
        if not (work / 'scaled.csv').is_file():
            raise RuntimeError('MATLAB did not write scaled.csv.')
        run('R', [rscript, '--vanilla', str(here / 'toggle_agy_smoke.R')], work, env)

        with (work / 'result.csv').open(encoding='utf-8', newline='') as handle:
            rows = list(csv.DictReader(handle))
        if len(rows) != 1 or float(rows[0]['mean']) != 4:
            raise RuntimeError(f'Unexpected result: {rows!r}; expected mean = 4.')
    print('PASS: Python -> MATLAB -> R -> Python (mean = 4)')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, RuntimeError, KeyError) as error:
        print(f'FAIL: {error}', file=sys.stderr)
        sys.exit(1)
