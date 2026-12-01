"""Check tiled FFT and compact periodic gauge against their full representations."""
from pathlib import Path
import argparse
import os
import shlex
import subprocess
import tempfile

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--build', type=Path, required=True)
parser.add_argument('--threads',type=int,default=1)
parser.add_argument('--ranks', type=int, nargs='+', default=[1, 3, 8])
args = parser.parse_args()
if args.threads<1:parser.error('threads must be positive')
build = args.build.resolve()
checker = root/'tools/check_forbidden_eigensolvers.py'
subprocess.run(['python3', str(checker), '--source-root', str(root/'src')], check=True)
original = shlex.split((build/'src/CMakeFiles/salmon.dir/link.txt').read_text())
includes = shlex.split(next(line.split('=', 1)[1] for line in
    (build/'src/CMakeFiles/salmon.dir/flags.make').read_text().splitlines()
    if line.startswith('Fortran_INCLUDES =')))
link = []
skip = False
for item in original[1:]:
    if skip:
        skip = False
    elif item == '-o':
        skip = True
    elif item.endswith('/main.f90.o'):
        continue
    elif item.endswith('.o'):
        link.append(str((build/'src'/item).resolve()))
    else:
        link.append(item)
env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
with tempfile.TemporaryDirectory(prefix='hsex-pair-workspaces-') as directory:
    work = Path(directory)
    for name in ('pair_fft_workspace', 'peierls_grid'):
        source = root/'testsuites/hsex'/f'fortran_{name}.f90'
        subprocess.run([original[0], '-fopenmp', '-fcheck=all', *includes,
                        '-c', str(source), '-o', str(work/f'{name}.o')], cwd=work, check=True)
    for tree in (build, work):
        subprocess.run(['python3', str(checker), '--object-tree', str(tree)], check=True)
    for name in ('pair_fft_workspace', 'peierls_grid'):
        executable = work/name
        subprocess.run([original[0], *link, str(work/f'{name}.o'), '-o', str(executable)], check=True)
        for ranks in (args.ranks if name == 'pair_fft_workspace' else [1]):
            subprocess.run(['mpiexec', '-n', str(ranks), str(executable)], cwd=work, env=env, check=True)
print('HSEX_PAIR_WORKSPACES_PASS')
