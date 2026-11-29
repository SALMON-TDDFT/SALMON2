"""Native point-grid regression: affine inversion across periodic cell boundaries."""
from pathlib import Path
import argparse
import os
import shlex
import subprocess
import tempfile
import shutil
import numpy as np

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--build', type=Path, required=True)
parser.add_argument('--geometry', action='store_true')
parser.add_argument('--boxes', type=int, choices=[2, 4], default=4)
parser.add_argument('--ranks', type=int, nargs='+', default=[1, 4])
args = parser.parse_args()
build = args.build.resolve()
work = Path(tempfile.mkdtemp(prefix='hsex-reference-inversion-'))
print('HSEX_TEST_WORK', work, flush=True)
source = root / ('testsuites/hsex/fortran_peierls.f90' if args.geometry else
                 'testsuites/hsex/fortran_reference_inversion.f90')
mesh = np.array([2, 2, 2])
sites = np.array([[i % 2, i // 2 % 2, i // 4] for i in range(8)])
k = (2 * sites - 1) * np.pi / 8
translations = np.where(2 * sites >= mesh, sites - mesh, sites) * 4.
with (work / 'hsex-w.bin').open('wb') as f:
    f.write(b'HXT1')
    np.array([4, 4, 4, 2, 2, 2, args.boxes, 1, 1], dtype='i4').tofile(f)
    for a in (np.eye(3)*4, k, np.zeros(3), np.zeros(64), [1.], translations):
        np.asarray(a, dtype='f8').tofile(f)
    # Constant real-space interaction is symmetric under every periodic inversion.
    np.full(args.boxes**6*8, .1, dtype='f8').tofile(f)
original = shlex.split((build / 'src/CMakeFiles/salmon.dir/link.txt').read_text())
link = []
skip = False
for item in original[1:]:
    if skip:
        skip = False
        continue
    if item == '-o':
        skip = True
    elif item.endswith('/main.f90.o'):
        continue
    elif item.endswith('.o'):
        link.append(str((build / 'src' / item).resolve()))
    else:
        link.append(item)
checker = root / 'tools/check_forbidden_eigensolvers.py'
subprocess.run(['python3', str(checker), '--source-root', str(root/'src')], check=True)
subprocess.run([original[0], '-fopenmp', '-fcheck=all', '-I'+str(build),
                '-c', str(source), '-o', 'driver.o'], cwd=work, check=True)
for tree in (build, work):
    subprocess.run(['python3', str(checker), '--object-tree', str(tree)], check=True)
subprocess.run([original[0], *link, str(work/'driver.o'), '-o', str(work/'test')],
               cwd=work, check=True)
env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
for ranks in args.ranks:
    result = subprocess.run(['mpiexec', '-n', str(ranks), str(work/'test')],
                            cwd=work, env=env, capture_output=True, text=True)
    print(result.stdout, end='', flush=True)
    print(result.stderr, end='', flush=True)
    result.check_returncode()
    if not args.geometry:
        rows = [line.split() for line in result.stdout.splitlines()
                if line.startswith('HSEX_GAUGE_BOUNDARY initial ')]
        assert rows, 'missing periodic-boundary weight diagnostic'
        expected = 1 - (1 - .5/args.boxes)**3
        # Constant W has identical count, L1 and squared-norm fractions.
        for value in rows[0][3:6]:
            assert abs(float(value) - expected) < 1e-11, (value, expected)

shutil.rmtree(work)
