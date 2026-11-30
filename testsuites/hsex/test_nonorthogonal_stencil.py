"""Compile the actual nonorthogonal stencil and check its discrete operator.

Optional reference-source/benchmark arguments measure an archived kernel with
identical compiler flags. Timing acceptance is deliberately opt-in for CI.
"""
from pathlib import Path
import argparse
import json
import os
import shlex
import subprocess
import tempfile

root = Path(__file__).resolve().parents[2]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--build', type=Path, required=True)
p.add_argument('--reference-source', type=Path)
p.add_argument('--benchmark', action='store_true')
p.add_argument('--require-speedup', type=float)
p.add_argument('--threads', type=int, default=1)
p.add_argument('--no-openmp', action='store_true')
p.add_argument('--work', type=Path)
a = p.parse_args()
if a.benchmark and a.reference_source is None:
    p.error('--benchmark requires --reference-source')
if a.require_speedup is not None and not a.benchmark:
    p.error('--require-speedup requires --benchmark')
if a.threads < 1:
    p.error('--threads must be positive')
build = a.build.resolve()
work = a.work.resolve() if a.work else Path(tempfile.mkdtemp(prefix='nonorthogonal-stencil-'))
work.mkdir(parents=True, exist_ok=True)
print('STENCIL_TEST_WORK', work, flush=True)
checker = root/'tools/check_forbidden_eigensolvers.py'
def check(*args):
    subprocess.run(['python3', str(checker), *args], check=True)
check('--source-root', str(root/'src'))
original = shlex.split((build/'src/CMakeFiles/salmon.dir/link.txt').read_text())
compiler = original[0]
flags = [*([] if a.no_openmp else ['-fopenmp']), '-cpp', '-O2', '-g', '-fallow-argument-mismatch',
         '-I'+str(work), '-I'+str(build), '-J'+str(work)]
if not a.benchmark:
    flags.append('-fcheck=all')
subprocess.run([compiler, *flags, '-c', str(root/'src/common/stencil.f90'),
                '-o', str(work/'stencil.o')], cwd=work, check=True)
objects = [str(work/'stencil.o')]
if a.reference_source:
    source = a.reference_source.read_text().replace('module stencil_sub', 'module stencil_reference')
    (work/'stencil_reference.f90').write_text(source)
    subprocess.run([compiler, *flags, '-c', str(work/'stencil_reference.f90'),
                    '-o', str(work/'reference.o')], cwd=work, check=True)
    objects.append(str(work/'reference.o'))
subprocess.run([compiler, *flags, '-fcheck=all', *(['-DSTENCIL_BENCHMARK'] if a.benchmark else []),
                '-c', str(root/'testsuites/hsex/fortran_nonorthogonal_stencil.f90'),
                '-o', str(work/'driver.o')], cwd=work, check=True)
objects.append(str(work/'driver.o'))
link = []
skip = False
for item in original[1:]:
    if skip:
        skip = False
    elif item == '-o':
        skip = True
    elif item.endswith('/main.f90.o') or item.endswith('/common/stencil.f90.o'):
        continue
    elif item.endswith('.o'):
        link.append(str((build/'src'/item).resolve()))
    else:
        link.append(item)
# Audit every application object, including unchanged objects outside work.
for directory in (build, work):
    check('--object-tree', str(directory))
subprocess.run([compiler, *([] if a.no_openmp else ['-fopenmp']), *link, *objects,
                '-o', str(work/'test')], cwd=work, check=True)
env = dict(os.environ, OMP_NUM_THREADS=str(a.threads), OPENBLAS_NUM_THREADS='1',
           VECLIB_MAXIMUM_THREADS='1')
run = subprocess.run([str(work/'test'), *(['benchmark'] if a.benchmark else [])],
                     env=env, cwd=work, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
(work/'run.log').write_text(run.stdout)
print(run.stdout, end='', flush=True)
run.check_returncode()
rows = []
for line in run.stdout.splitlines():
    if line.startswith('NONORTHOGONAL_BENCH '):
        v = line.split()
        rows.append(dict(grid=int(v[1]), repeats=int(v[2]), old_seconds=float(v[3]),
                         new_seconds=float(v[4]), speedup=float(v[5]),
                         old_min=float(v[6]), new_min=float(v[7]),
                         old_max=float(v[8]), new_max=float(v[9])))
(work/'benchmark.json').write_text(json.dumps({'threads': a.threads, 'cases': rows}, indent=2)+'\n')
if a.require_speedup is not None:
    assert rows and all(v['speedup'] >= a.require_speedup for v in rows), 'speedup acceptance not met'
