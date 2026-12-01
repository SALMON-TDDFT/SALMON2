"""Native ACE screened-exchange regression on point-grid and coarse boxes."""
from pathlib import Path
import argparse
import os
import shlex
import shutil
import subprocess
import tempfile
import numpy as np

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--build', type=Path, required=True)
parser.add_argument('--boxes', type=int, choices=[2, 4], default=4)
parser.add_argument('--cohsex', action='store_true')
parser.add_argument('--ranks', type=int, nargs='+', default=[1, 2])
args = parser.parse_args()
if args.cohsex and args.boxes != 4:
    parser.error('Delta COHSEX needs one box per grid point')
build = args.build.resolve()
work = Path(tempfile.mkdtemp(prefix='hsex-ace-'))
print('HSEX_TEST_WORK', work, flush=True)

no, boxes = 3, args.boxes
na = boxes**3
mesh = np.array([2, 2, 2])
sites = np.array([[i % 2, i // 2 % 2, i // 4] for i in range(8)])
k = (2 * sites - 1) * np.pi / 8
translations = np.where(2 * sites >= mesh, sites - mesh, sites) * 4.
# Box centres as in hsex_init: mean position of the grid points of each box.
step = 4 // boxes
centres = np.array([[(i + .5 * (step - 1)) for i in idx] for idx in
                    ((a % boxes * step, a // boxes % boxes * step, a // boxes**2 * step)
                     for a in range(na))], dtype=float)


def kernel(scale):
    """Periodised Gaussian on the 8 bohr supercell plus a small identity: positive definite."""
    images = np.array([[x, y, z] for x in (-8, 0, 8) for y in (-8, 0, 8) for z in (-8, 0, 8)], dtype=float)
    columns = []
    for t in translations:
        d = centres[:, None, :] - centres[None, :, :] - t
        g = np.exp(-((d[:, :, None, :] + images) ** 2).sum(-1) / (2 * 1.5**2)).sum(-1)
        if not t.any():
            g = g + .05 * np.eye(na)
        # Column-major pair order p = a + na*b.
        columns.append(scale * .3 * g.T.reshape(-1))
    return columns


def header(f, magic):
    f.write(magic)
    np.array([4, 4, 4, 2, 2, 2, boxes, no, 1], dtype='i4').tofile(f)
    for a in (np.eye(3) * 4, k, np.zeros(3), np.zeros(64), [1.], translations):
        np.asarray(a, dtype='f8').tofile(f)


with (work / 'hsex-w.bin').open('wb') as f:
    header(f, b'HXT1')
    for column in kernel(1.):
        column.astype('f8').tofile(f)
with (work / 'updated-w.bin').open('wb') as f:
    header(f, b'HXP1')
    for column in kernel(.8):
        column.astype('f8').tofile(f)
    np.array([1, no], dtype='i4').tofile(f)
    np.zeros((2, 8, no)).tofile(f)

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
subprocess.run(['python3', str(checker), '--source-root', str(root / 'src')], check=True)
subprocess.run([original[0], '-fopenmp', '-fcheck=all', '-I' + str(build), '-c',
                str(root / 'testsuites/hsex/fortran_ace_action.f90'), '-o', 'driver.o'], cwd=work, check=True)
for tree in (build, work):
    subprocess.run(['python3', str(checker), '--object-tree', str(tree)], check=True)
subprocess.run([original[0], *link, str(work / 'driver.o'), '-o', str(work / 'test')], cwd=work, check=True)
env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
offspan = []
for ranks in args.ranks:
    command = ['mpiexec', '-n', str(ranks), str(work / 'test')] + (['cohsex'] if args.cohsex else [])
    result = subprocess.run(command, cwd=work, env=env, capture_output=True, text=True)
    print(result.stdout, end='', flush=True)
    print(result.stderr, end='', flush=True)
    result.check_returncode()
    assert 'HSEX_ACE_FALLBACK' not in result.stdout, 'unexpected box fallback'
    offspan.append([line for line in result.stdout.splitlines() if line.startswith('HSEX_ACE_OFFSPAN')])
# The off-span approximation is layout independent.
assert all(v == offspan[0] for v in offspan), offspan
shutil.rmtree(work)
