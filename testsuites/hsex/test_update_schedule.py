#!/usr/bin/env python3
"""Fixed and deposited-energy screening schedules (module-only, no MPI)."""
import argparse
import subprocess
import tempfile
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument('--fc', required=True)
args = parser.parse_args()
root = Path(__file__).resolve().parents[2]
with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    sources = [root / 'src/common/hsex_update_schedule.f90', root / 'testsuites/hsex/fortran_update_schedule.f90']
    objects = []
    for source in sources:
        obj = work / (source.stem + '.o')
        subprocess.run([args.fc, '-fcheck=all', '-c', str(source), '-o', str(obj)], cwd=work, check=True)
        objects.append(str(obj))
    subprocess.run([args.fc, *objects, '-o', str(work / 'test')], cwd=work, check=True)
    result = subprocess.run([str(work / 'test')], cwd=work, capture_output=True, text=True, check=True)
    print(result.stdout, end='')
    assert 'HSEX_UPDATE_SCHEDULE_ENERGY_PASS' in result.stdout
