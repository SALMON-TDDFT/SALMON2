#!/usr/bin/env python
"""For each case run DFT-MD, then a static run at the coordinates of its last step.

usage: launcher.py "<command which starts SALMON>"
"""
import os
import shlex
import shutil
import subprocess
import sys

# cutoff_r, cutoff_r_buff (Angstrom) and number of MD steps of each case.
# An O-H image pair starts at 5.090 A and ends near 4.90 A (a) or 4.83 A (b),
# so it starts inside the buffer in (a) and outside it in (b). No ion of (a) moves
# by half the buffer: only a list that holds the buffer finds the pair.
CASES = {
    "a": {"cutoff_r": 5.02, "cutoff_r_buff": 0.50, "nt": 9},
    "b": {"cutoff_r": 4.92, "cutoff_r_buff": 0.05, "nt": 12},
}

# initial coordinates (Angstrom) and species index
ATOMS = [
    ("H", (3.55908403, 2.48190608, 2.50003451), 1),
    ("H", (2.48189998, 3.55908246, 2.50002600), 1),
    ("O", (2.61768087, 2.61768023, 2.49992927), 2),
]
CELL = 5.0

# initial velocities (a.u.): only the first H moves, out of the molecular plane
VELOCITIES = [(0.0, 0.0, 0.005), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)]

PSEUDOS = ["H_rps.dat", "O_rps.dat"]

DECK = """&calculation
  theory = '{theory}'
/
&control
  sysname = 'H2O'
/
&units
  unit_system = 'A_eV_fs'
/
&system
  yn_periodic = 'y'
  al(1:3) = 5d0, 5d0, 5d0
  nstate = 8
  nelec = 8
  nelem = 2
  natom = 3
/
&pseudo
  iZatom(1) = 1
  iZatom(2) = 8
  file_pseudo(1) = './H_rps.dat'
  file_pseudo(2) = './O_rps.dat'
  Lloc_ps(1) = 1
  Lloc_ps(2) = 1
/
&functional
  xc = 'PZ'
/
&rgrid
  num_rgrid = 24, 24, 24
/
&kgrid
  num_kgrid = 1, 1, 1
/
&scf
  nscf = 300
  threshold = 1d-9
/
&ewald
  aewald = 0.05d0
  cutoff_r = {cutoff_r:.4f}d0
  cutoff_r_buff = {cutoff_r_buff:.4f}d0
/
{extra}&atomic_coor
{coor}/
"""

MD_EXTRA = """&tgrid
  dt = 0.2d0
  nt = {nt}
/
&md
  ensemble = 'NVE'
  file_ini_velocity = './velocity.dat'
  step_update_ps = 1
/
&analysis
  yn_out_rvf_rt = 'y'
  out_rvf_rt_step = 1
/
"""


def coor_lines(positions):
    return "".join("  '%s' %.10f %.10f %.10f %d\n" % (name, r[0], r[1], r[2], k)
                   for (name, _, k), r in zip(ATOMS, positions))


def last_frame(path):
    """positions (Angstrom) and forces (Ha/bohr) of the last frame of a trajectory"""
    with open(path) as f:
        lines = f.read().splitlines()
    natom = len(ATOMS)
    frame = lines[-natom:]
    if len(frame) != natom or any("#f=" not in line for line in frame):
        raise ValueError("incomplete trajectory: %s" % path)
    positions = [[float(x) for x in line.split("#v=")[0].split()[1:4]] for line in frame]
    forces = [[float(x) for x in line.split("#f=")[1].split()[0:3]] for line in frame]
    return positions, forces


def run(command, directory, deck, outputs):
    if not os.path.isdir(directory):
        os.makedirs(directory)
    for name in outputs + ["outputfile"]:
        path = os.path.join(directory, name)
        if os.path.exists(path):
            os.remove(path)
    for name in PSEUDOS:
        shutil.copy(os.path.join("..", "pseudo", name), directory)
    with open(os.path.join(directory, "inputfile"), "w") as f:
        f.write(deck)
    with open(os.path.join(directory, "inputfile")) as fin:
        with open(os.path.join(directory, "outputfile"), "w") as fout:
            return subprocess.call(command, stdin=fin, stdout=fout,
                                   stderr=subprocess.STDOUT, cwd=directory)


def main():
    command = shlex.split(sys.argv[1])
    status = []
    for case in sorted(CASES):
        p = CASES[case]

        md_dir = "md_" + case
        if not os.path.isdir(md_dir):
            os.makedirs(md_dir)
        with open(os.path.join(md_dir, "velocity.dat"), "w") as f:
            for v in VELOCITIES:
                f.write("%.10f %.10f %.10f\n" % v)
        deck = DECK.format(theory="dft_md", extra=MD_EXTRA.format(nt=p["nt"]),
                           coor=coor_lines([a[1] for a in ATOMS]),
                           cutoff_r=p["cutoff_r"], cutoff_r_buff=p["cutoff_r_buff"])
        rc = run(command, md_dir, deck, ["H2O_trj.xyz", "H2O_dft_md.data"])
        status.append((md_dir, rc))

        static_dir = "static_" + case
        try:
            positions = last_frame(os.path.join(md_dir, "H2O_trj.xyz"))[0]
        except (IOError, OSError, ValueError) as error:
            print(error)
            status.append((static_dir, "not-run"))
            continue
        # no buffer here: a sum that runs over buffered pairs then differs
        deck = DECK.format(theory="dft", extra="", coor=coor_lines(positions),
                           cutoff_r=p["cutoff_r"], cutoff_r_buff=0.0)
        rc = run(command, static_dir, deck, ["H2O_info.data"])
        status.append((static_dir, rc))

    with open("run_status.txt", "w") as f:
        for name, rc in status:
            f.write("%s %s\n" % (name, rc))
            print("exit status of %s: %s" % (name, rc))
    sys.exit(0 if all(rc == 0 for _, rc in status) else 1)


if __name__ == "__main__":
    main()
