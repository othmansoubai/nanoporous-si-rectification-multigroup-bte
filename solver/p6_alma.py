#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
p6_alma.py  --  Paper 6, Stage 2b (part 2), step 1: silicon phonon data at other temperatures
=============================================================================================

WHY
---
The four-group silicon model of Paper 6 was built from AlmaBTE mode tables at 250, 275, 300,
325 and 350 K (Phase 15). To compute the rectification at another mean temperature T_m we need
the same tables at T_m - 50, T_m - 25, T_m, T_m + 25 and T_m + 50 K. This script rebuilds the
AlmaBTE chain of Phases 11-15 and writes the mode tables for 100 ... 750 K in steps of 25 K
(27 temperatures, 22 of them new), which gives mean temperatures from 150 to 700 K.

It reproduces the ARCHIVED chain, with nothing new in the physics:
  source      github.com/mrm24/almaBTE, commit 504ed8c7 (the 'main' branch used on 20 Oct 2026),
              with the same C++11 patch (four std::make_unique -> alma::make_unique in VCAbuilder)
  inputs      silicon POSCAR and force constants of the AlmaBTE database (Si.tar.xz)
  grid        32 x 32 x 32 (196,608 modes), executable phononinfo, one run per temperature

PRE-REGISTERED ACCEPTANCE (fixed 11 Nov 2026, before any 32^3 run of this script)
  A1  smoke test: the 8^3 mode table at 300 K has the SHA-256 of the archived Phase 13 file
      (00596d49...). It proves that the compiled programs and the silicon inputs are the same
      as in October. (Checked by Claude on a different machine: 8^3, 12^3, 16^3 and 24^3 are
      byte-identical to the archived Phase 13 files, with and without MPI.)
  A2  the five 32^3 tables at 250, 275, 300, 325 and 350 K have the SHA-256 of the archived
      Phase 15 files. If a file is not byte-identical, it is compared number by number and
      accepted only if every C, tau and velocity agrees to 2e-5 relative (print precision);
      the summary then says "numerically equivalent, not byte-identical".
  Only if A1 and A2 pass are the new temperatures used.

SUBCOMMANDS
  build    install the libraries (apt), fetch and patch the source, compile spglib, the
           framework, VCAbuilder and phononinfo one after the other (version 2, 12 Nov 2026:
           a parallel build of all targets at once fails on machines with many CPUs),
           fetch the silicon inputs                                   (about 5 minutes)
  smoke    A1                                                         (about 10 seconds)
  h5       the 32^3 phonon file: an uploaded Si_32_32_32.h5 with the recorded SHA-256 is used
           if present, otherwise it is rebuilt with VCAbuilder        (76 min on 1 process in
           October; here it runs on several MPI processes)
  sweep    phononinfo at every temperature, several at once; resumable (about 3 min each)
  check    A2
  all      build, smoke, h5, sweep, check in this order (for a background run)

Nothing outside this folder is touched, except the apt packages.
Prepared with Claude for O. Soubai, 11 Nov 2026. Every number comes from running it.
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

BASE = Path(__file__).resolve().parent
ALMA = BASE / 'alma'                      # source, build and simulation folders
SIM = ALMA / 'sim'
OUT = BASE / 'work' / 'phononinfo'        # the mode tables used by p6_tempmap.py
LOGS = ALMA / 'logs'
STATUS = ALMA / 'alma_status.json'

COMMIT = '504ed8c7ae2edec5bc65baa6c301e01b6f83f78e'
SOURCE_URLS = [f'https://github.com/mrm24/almaBTE/archive/{COMMIT}.tar.gz',
               'https://github.com/mrm24/almaBTE/archive/refs/heads/main.tar.gz']
SI_URL = 'https://almabte.bitbucket.io/database/Si.tar.xz'
SI_TAR_SHA256 = 'b4d9d0299ea840f89d7349c31664e489abc8143b4e78d3c0d1c29fa4e3c80d42'
# silicon inputs as found in the source tree (test_resources/Si); used to compare and as fallback
SI_INPUT_SHA256 = {
    'FORCE_CONSTANTS': 'c99cb6cb28ab02e5b94dffa978f66eb76055e40cf639ad100f8231abd8bd2433',
    'FORCE_CONSTANTS_3RD': 'eed520a9e1b8b84a93b41b7f36247baed606831a554be835861d50dc9db00250',
    'POSCAR': 'fcc522ca942ec76ab6a68333377555d6ed855579ea975fc3dfa40b47c79ba428',
    '_metadata': '2ba420576ba05474b56aad3872d4fe78ba71ced5637bf8efa3250d7e122d51ca',
}
H5_SHA256 = 'd2f47bf9d5699e8a2a5b2795e27cd4f349eaad387896e0dd07d7420ea55572aa'   # October file
H5_BYTES = 1452386954
# archived mode tables (Phase 13 at 300 K for the small grids, Phase 15 for 32^3)
SMOKE_SHA256 = {8: '00596d49ff7b232bd9e336441a6173759927a89755e4e795420c2bdbe47210ff',
                12: 'ca90bdbf1684bf0dc4d2df50a6353b5f7a955bb2ac7c3f3fa0af1aaa9fe6c3ec',
                16: '87619496fc3fdcb0f1d308b14677adcf74eea25b08db1db1cc6a44d2b9faf9e7',
                24: 'ba3d8fb6462e2bb16e49598fe9346b0bf7da1b6b291e993f36fa3e1212649e26'}
ARCHIVED_SHA256 = {250: 'b3cc702cd09a376f4ddd82f0049dcc18233e37a3d3153ad9ba167e16de7baf60',
                   275: 'aa7896d8c0a5512b06174ac4e3456094912cebf2f37d7cbb9b9ccfcf8e8b1e65',
                   300: '98510b5532cd37d43df17990f442cf5afe0522dfe6c7cc3295a78a67e5d7a6ce',
                   325: 'b22ec29cd0a74fff54f4505440edbca75b7e742909cc7009416c2fc6daa28154',
                   350: 'f9600f494f5414ee1912bd61bcdc50917703c969f82c025e47f815c5a9883a0a'}
GRID = 32
TEMPS = list(range(100, 751, 25))         # 27 temperatures -> T_m = 150 ... 700 K
RAM_PER_PHONONINFO_GB = 10.0              # allowance per 32^3 phononinfo process (measured peak: about 6 GB)
APT = ['build-essential', 'cmake', 'gfortran', 'pkg-config', 'libboost-all-dev', 'libhdf5-dev',
       'libopenmpi-dev', 'openmpi-bin', 'libeigen3-dev', 'zlib1g-dev', 'xz-utils']


# ----------------------------------------------------------------------------------------
# small helpers
# ----------------------------------------------------------------------------------------
def ok(flag):
    return 'PASS' if flag else 'FAIL'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def status(**kw):
    """Small JSON record of what was done (provenance), updated at every step."""
    s = json.loads(STATUS.read_text()) if STATUS.exists() else {}
    s.update(kw)
    STATUS.parent.mkdir(parents=True, exist_ok=True)
    STATUS.write_text(json.dumps(s, indent=2, default=str))
    return s


def run(cmd, label, cwd=None, timeout=None, check=True, env_extra=None):
    """Run a command with its output in alma/logs/<label>.log; return (exit code, seconds)."""
    LOGS.mkdir(parents=True, exist_ok=True)
    log = LOGS / f'{label}.log'
    env = os.environ.copy()
    env.update({'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1'})
    env.update(env_extra or {})
    t = time.monotonic()
    with open(log, 'w') as f:
        f.write('Command: ' + ' '.join(str(c) for c in cmd) + f'\nWorking directory: {cwd or os.getcwd()}\n\n')
        f.flush()
        try:
            rc = subprocess.call([str(c) for c in cmd], cwd=cwd, stdout=f, stderr=subprocess.STDOUT,
                                 env=env, timeout=timeout)
        except subprocess.TimeoutExpired:
            rc = -9
    sec = round(time.monotonic() - t, 1)
    print(f'   {label}: exit code {rc}, {sec} s   (log: {log})', flush=True)
    if rc and check:
        lines = log.read_text(errors='replace').splitlines()
        first = [l for l in lines if 'error' in l.lower() and 'warning' not in l.lower()][:8]
        if first:                                    # the cause is usually the FIRST error line
            print('   ---- first error lines of the log ----\n   ' + '\n   '.join(l[:300] for l in first))
        print('   ---- last lines of the log ----\n   ' + '\n   '.join(l[:300] for l in lines[-8:]))
        raise RuntimeError(f'{label} failed (exit code {rc})')
    return rc, sec


def ram_gb():
    try:
        for line in open('/proc/meminfo'):
            if line.startswith('MemAvailable'):
                return int(line.split()[1]) / 1e6
    except OSError:
        pass
    return 8.0


def exe(name):
    return ALMA / 'build' / 'src' / name


def have_exes():
    return all(exe(n).is_file() and os.access(exe(n), os.X_OK) for n in ('VCAbuilder', 'phononinfo'))


def download(url, path, timeout=120):
    print(f'   downloading {url}', flush=True)
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 p6_alma/1.0'})
    tmp = Path(str(path) + '.part')
    with urllib.request.urlopen(req, timeout=timeout) as src, open(tmp, 'wb') as dst:
        shutil.copyfileobj(src, dst)
    if tmp.stat().st_size < 1000:
        tmp.unlink()
        raise RuntimeError(f'download too small: {url}')
    tmp.replace(path)
    return path


def untar_safe(archive, dest):
    """Extract a tar archive, refusing paths that leave the destination and any links."""
    dest = Path(dest).resolve()
    with tarfile.open(archive, 'r:*') as tar:
        for m in tar.getmembers():
            target = (dest / m.name).resolve()
            if not (target == dest or dest in target.parents) or m.issym() or m.islnk():
                raise ValueError(f'unsafe archive member: {m.name}')
        try:
            tar.extractall(dest, filter='data')      # recent Python: the safe extraction mode
        except TypeError:                            # older Python without the filter argument
            tar.extractall(dest)


def table_name(grid, T):
    return f'Si_{grid}_{grid}_{grid}_{T}K.phononinfo'


# ----------------------------------------------------------------------------------------
# 1. build
# ----------------------------------------------------------------------------------------
def source_dir():
    hits = sorted((ALMA / 'source').glob('*/src/VCAbuilder.cpp'))
    return hits[0].parent.parent if hits else None


def cmd_build(args):
    print('=' * 96 + '\nAlmaBTE build (the Phase 11 recipe)\n' + '=' * 96)
    ALMA.mkdir(parents=True, exist_ok=True)
    if have_exes() and (SIM / 'Si' / 'FORCE_CONSTANTS_3RD').exists() and not args.force:
        print('   executables and silicon inputs already present - nothing to do')
        return 0
    # ---- libraries
    if not args.no_apt:
        if not shutil.which('apt-get'):
            raise RuntimeError('apt-get not found: this step needs Ubuntu/Debian (Colab is fine)')
        run(['apt-get', 'update', '-qq'], 'apt_update', timeout=900, check=False)
        run(['apt-get', 'install', '-y', '-qq', *APT], 'apt_install', timeout=2400,
            env_extra={'DEBIAN_FRONTEND': 'noninteractive'})
    # ---- source
    src = source_dir()
    if src is None:
        (ALMA / 'source').mkdir(exist_ok=True)
        if args.source_dir:                       # a local copy of the repository (testing)
            shutil.copytree(args.source_dir, ALMA / 'source' / 'almaBTE-local',
                            ignore=shutil.ignore_patterns('.git'))
            status(source='local copy ' + str(args.source_dir))
        else:
            errors = []
            for url in SOURCE_URLS:
                try:
                    arch = download(url, ALMA / 'almabte_source.tar.gz')
                    untar_safe(arch, ALMA / 'source')
                    status(source_url=url, source_archive_sha256=sha256(arch))
                    break
                except Exception as exc:          # try the next address
                    errors.append(f'{url}: {exc}')
            else:
                raise RuntimeError('AlmaBTE source could not be downloaded: ' + '; '.join(errors))
        src = source_dir()
        if src is None:
            raise RuntimeError('the source tree has no src/VCAbuilder.cpp')
    print(f'   source: {src}')
    # ---- the C++11 patch of Phase 11 (exactly four replacements, otherwise stop)
    vca = src / 'src' / 'VCAbuilder.cpp'
    text = vca.read_text()
    n_std, n_alma = text.count('std::make_unique<'), text.count('alma::make_unique<')
    if n_std == 4:
        vca.write_text(text.replace('std::make_unique<', 'alma::make_unique<'))
    elif not (n_std == 0 and n_alma >= 4):
        raise RuntimeError(f'unexpected VCAbuilder.cpp (std::make_unique count {n_std}); not patched')
    cm = src / 'CMakeLists.txt'
    ctext, n = re.subn(r'set\s*\(\s*CMAKE_CXX_STANDARD\s+(?:11|14|17|20)\s*\)', 'set(CMAKE_CXX_STANDARD 11)',
                       cm.read_text(), count=1)
    if n != 1:
        raise RuntimeError('unexpected CMakeLists.txt (C++ standard line not found)')
    cm.write_text(ctext)
    status(patch=dict(make_unique_replaced=n_std, vca_sha256=sha256(vca), cmake_sha256=sha256(cm)))
    print(f'   patch: {n_std} std::make_unique replaced (0 = already patched)')
    # ---- compile
    jobs = max(2, min(8, (os.cpu_count() or 2)))
    run(['cmake', '-S', src, '-B', ALMA / 'build', '-DCMAKE_BUILD_TYPE=Release',
         '-DBoost_NO_BOOST_CMAKE=ON', '-DCMAKE_CXX_STANDARD=11'], 'cmake_configure', timeout=900)
    # Staged compilation (correction of 12 Nov 2026). AlmaBTE builds the spglib library as an
    # external project, but its build files do not make the framework wait for the spglib
    # headers: with many parallel jobs symmetry.cpp is compiled too early and stops with
    # "spglib/spglib.h: No such file". The targets are therefore built one after the other,
    # spglib first. The compiled programs are the same; only the order of the work changes.
    for target, par in (('spglib', 1), ('alma_framework', jobs), ('VCAbuilder', jobs), ('phononinfo', jobs)):
        run(['cmake', '--build', ALMA / 'build', '--target', target, '--parallel', str(par)],
            f'cmake_compile_{target}', timeout=7200)
    if not have_exes():
        raise RuntimeError('compilation finished but the executables are missing')
    # ---- silicon inputs: database archive (as in October), else the copy in the source tree
    si = SIM / 'Si'
    si.mkdir(parents=True, exist_ok=True)
    origin = None
    if not args.no_database:
        try:
            arch = download(SI_URL, ALMA / 'Si.tar.xz', timeout=180)
            got = sha256(arch)
            if got != SI_TAR_SHA256:
                print(f'   WARNING: Si.tar.xz SHA-256 {got[:16]}... differs from the October record')
            untar_safe(arch, SIM)
            origin = f'AlmaBTE database Si.tar.xz (sha256 {got})'
        except Exception as exc:
            print(f'   database download failed ({exc}); using test_resources/Si of the source tree')
    if origin is None:
        for name in SI_INPUT_SHA256:
            shutil.copy(src / 'test_resources' / 'Si' / name, si / name)
        origin = 'test_resources/Si of the source tree'
    same = {n: (si / n).exists() and sha256(si / n) == h for n, h in SI_INPUT_SHA256.items()}
    status(si_inputs=origin, si_inputs_identical_to_source_tree=same)
    print(f'   silicon inputs: {origin}')
    print('   the four input files are identical to test_resources/Si of the source tree: '
          + ('yes' if all(same.values()) else f'NO {same}'))
    print('BUILD DONE')
    return 0


# ----------------------------------------------------------------------------------------
# 2. phonon file (VCAbuilder) and mode tables (phononinfo)
# ----------------------------------------------------------------------------------------
def xml_for(grid):
    p = SIM / f'build_Si_{grid}.xml'
    p.write_text(f'<singlecrystal>\n<compound name="Si"/>\n'
                 f'<gridDensity A="{grid}" B="{grid}" C="{grid}"/>\n</singlecrystal>\n')
    return p


def h5_path(grid):
    return SIM / 'Si' / f'Si_{grid}_{grid}_{grid}.h5'


def make_h5(grid, nproc):
    """Phonon file for one grid: VCAbuilder on nproc MPI processes, one process as fallback."""
    h5 = h5_path(grid)
    if h5.exists() and h5.stat().st_size > 0:
        print(f'   {h5.name} already present ({h5.stat().st_size:,} bytes)')
        return h5
    xml = xml_for(grid)
    rc = 1
    if nproc > 1 and shutil.which('mpirun'):
        # settings that make Open MPI work as root inside a container (Colab); harmless elsewhere.
        # Checked: 2 and 5 MPI processes give mode tables byte-identical to the one-process files.
        mpi_env = {'OMPI_ALLOW_RUN_AS_ROOT': '1', 'OMPI_ALLOW_RUN_AS_ROOT_CONFIRM': '1',
                   'OMPI_MCA_btl_vader_single_copy_mechanism': 'none'}
        rc, sec = run(['mpirun', '--allow-run-as-root', '--oversubscribe', '-np', nproc,
                       exe('VCAbuilder'), xml], f'VCAbuilder_{grid}_mpi{nproc}', cwd=SIM, check=False,
                      timeout=5400, env_extra=mpi_env)
        if rc or not h5.exists():
            print('   the MPI run did not produce the file; running on one process instead')
            if h5.exists():
                h5.unlink()
            rc = 1
        else:
            status(**{f'VCAbuilder_{grid}': dict(mpi_processes=nproc, seconds=sec)})
    if rc:
        rc, sec = run([exe('VCAbuilder'), xml], f'VCAbuilder_{grid}_serial', cwd=SIM)
        status(**{f'VCAbuilder_{grid}': dict(mpi_processes=1, seconds=sec)})
    if not h5.exists() or h5.stat().st_size == 0:
        raise RuntimeError(f'VCAbuilder did not write {h5}')
    return h5


def cmd_smoke(args):
    print('=' * 96 + '\nA1  smoke test: 8^3 grid at 300 K against the archived Phase 13 file\n' + '=' * 96)
    if not have_exes():
        raise RuntimeError('run "build" first')
    grid = args.grid
    h5 = make_h5(grid, 1)
    run([exe('phononinfo'), h5, '300.0'], f'phononinfo_{grid}_300K', cwd=SIM)
    got = sha256(SIM / table_name(grid, 300))
    good = got == SMOKE_SHA256[grid]
    print(f'   {table_name(grid, 300)}  sha256 {got}')
    print(f'   archived (Phase 13)        sha256 {SMOKE_SHA256[grid]}')
    print(f'A1  byte-identical to the archived file: {ok(good)}')
    status(A1=dict(grid=grid, sha256=got, identical=good))
    return 0 if good else 1


def cmd_h5(args):
    print('=' * 96 + f'\n{GRID}^3 phonon file\n' + '=' * 96)
    if not have_exes():
        raise RuntimeError('run "build" first')
    h5 = h5_path(GRID)
    up = Path(args.uploaded) if args.uploaded else None
    if not h5.exists() and up and up.exists():
        print(f'   uploaded file found: {up} ({up.stat().st_size:,} bytes); checking SHA-256 ...', flush=True)
        got = sha256(up)
        if got == H5_SHA256:
            shutil.move(str(up), str(h5))
            status(h5=dict(origin='uploaded October file', sha256=got))
            print('   it is the October file (SHA-256 matches) - used as it is')
        else:
            print(f'   SHA-256 {got[:16]}... is not the October file - ignored, rebuilding')
    if not h5.exists():
        ncpu = os.cpu_count() or 2
        nproc = args.np if args.np else max(1, min(12, ncpu // 2))
        print(f'   rebuilding with VCAbuilder on {nproc} MPI process(es) '
              f'(October: 4536 s on one process)', flush=True)
        make_h5(GRID, nproc)
        status(h5=dict(origin='rebuilt with VCAbuilder', bytes=h5.stat().st_size))
    print(f'   {h5}  {h5.stat().st_size:,} bytes  (October file: {H5_BYTES:,} bytes)')
    print('H5 DONE')
    return 0


def cmd_sweep(args):
    print('=' * 96 + f'\nphononinfo sweep on the {args.grid}^3 grid\n' + '=' * 96)
    grid = args.grid
    h5 = h5_path(grid)
    if not h5.exists():
        raise RuntimeError('run "h5" first')
    OUT.mkdir(parents=True, exist_ok=True)
    todo = [T for T in args.temps if not (OUT / table_name(grid, T)).exists() or args.force]
    for T in args.temps:
        if T not in todo:
            print(f'   {T:4d} K: already done - skipped')
    if grid == GRID:
        par = args.parallel if args.parallel else max(1, min(4, int(ram_gb() // RAM_PER_PHONONINFO_GB)))
    else:
        par = args.parallel or 2
    print(f'   {len(todo)} temperature(s) to run, {par} at a time (free RAM {ram_gb():.0f} GB)', flush=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update({'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'})
    running, queue, failed = {}, list(todo), []
    t0 = time.monotonic()
    while queue or running:
        while queue and len(running) < par:
            T = queue.pop(0)
            # each temperature runs in its own folder: phononinfo writes into the working folder
            wd = SIM / f'run_{grid}_{T}K'
            wd.mkdir(exist_ok=True)
            log = open(LOGS / f'phononinfo_{grid}_{T}K.log', 'w')
            p = subprocess.Popen([str(exe('phononinfo')), str(h5), f'{float(T)}'], cwd=wd,
                                 stdout=log, stderr=subprocess.STDOUT, env=env)
            running[T] = (p, log, wd, time.monotonic())
        time.sleep(2)
        for T in list(running):
            p, log, wd, t1 = running[T]
            if p.poll() is None:
                continue
            log.close()
            del running[T]
            f = wd / table_name(grid, T)
            if p.returncode == 0 and f.exists() and f.stat().st_size > 0:
                shutil.move(str(f), str(OUT / f.name))
                shutil.rmtree(wd, ignore_errors=True)
                print(f'   {T:4d} K: done in {time.monotonic() - t1:6.0f} s  '
                      f'({(OUT / f.name).stat().st_size:,} bytes)   '
                      f'[{time.monotonic() - t0:6.0f} s elapsed, {len(queue) + len(running)} left]',
                      flush=True)
            else:
                failed.append(T)
                print(f'   {T:4d} K: FAILED (exit code {p.returncode}); see {LOGS}/phononinfo_{grid}_{T}K.log',
                      flush=True)
    status(sweep=dict(grid=grid, temperatures=args.temps, failed=failed))
    print('SWEEP DONE' if not failed else f'SWEEP INCOMPLETE: failed {failed} (run "sweep" again)')
    return 1 if failed else 0


def compare_tables(a, b):
    """Largest relative difference between two mode tables (columns C, tau, vx, vy, vz)."""
    import numpy as np
    x = np.loadtxt(a, delimiter=',', skiprows=1)
    y = np.loadtxt(b, delimiter=',', skiprows=1)
    if x.shape != y.shape or not np.array_equal(x[:, :2], y[:, :2]):
        return float('inf')
    scale = np.maximum(np.abs(y[:, 6:11]).max(axis=0), 1e-300)        # per-column scale
    return float((np.abs(x[:, 6:11] - y[:, 6:11]) / scale).max())


def cmd_check(args):
    print('=' * 96 + '\nA2  the five 32^3 tables of Phase 15 are reproduced\n' + '=' * 96)
    res, good = {}, True
    for T, ref in ARCHIVED_SHA256.items():
        f = OUT / table_name(GRID, T)
        if not f.exists():
            print(f'   {T} K: file missing')
            good = False
            continue
        got = sha256(f)
        same = got == ref
        note = 'byte-identical to the archived Phase 15 file'
        if not same:
            arch = Path(args.archived) / f.name if args.archived else None
            if arch and arch.exists():
                d = compare_tables(f, arch)
                same = d <= 2e-5
                note = f'NOT byte-identical; largest relative difference {d:.2e} -> ' + \
                       ('numerically equivalent' if same else 'DIFFERENT')
            else:
                note = ('NOT byte-identical. Upload the archived Phase 15 table and give its folder '
                        'with --archived to compare the numbers')
        res[T] = dict(sha256=got, accepted=same, note=note)
        good &= same
        print(f'   {T} K: {note}')
    status(A2=res, A2_pass=good)
    print(f'A2  {ok(good)}')
    return 0 if good else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name, fn in (('build', cmd_build), ('smoke', cmd_smoke), ('h5', cmd_h5), ('sweep', cmd_sweep),
                     ('check', cmd_check), ('all', None)):
        p = sub.add_parser(name)
        p.set_defaults(fn=fn)
        p.add_argument('--no-apt', action='store_true', help='libraries are already installed')
        p.add_argument('--no-database', action='store_true', help='do not download Si.tar.xz')
        p.add_argument('--source-dir', default=None, help='local copy of the almaBTE repository')
        p.add_argument('--force', action='store_true')
        p.add_argument('--grid', type=int, default=8 if name == 'smoke' else GRID)
        p.add_argument('--uploaded', default='/content/Si_32_32_32.h5',
                       help='October phonon file, if you uploaded it')
        p.add_argument('--np', type=int, default=0, help='MPI processes for VCAbuilder (0 = automatic)')
        p.add_argument('--temps', type=int, nargs='+', default=TEMPS)
        p.add_argument('--parallel', type=int, default=0, help='phononinfo runs at once (0 = automatic)')
        p.add_argument('--archived', default=None, help='folder with archived Phase 15 tables (A2 fallback)')
    args = ap.parse_args()
    try:
        if args.cmd == 'all':                      # the smoke test always uses the 8^3 grid
            g = args.grid
            args.grid = 8
            rc = cmd_build(args) or cmd_smoke(args)
            args.grid = g
            rc = rc or cmd_h5(args) or cmd_sweep(args) or cmd_check(args)
            print('\nALMA CHAIN COMPLETE: the mode tables are in ' + str(OUT) if not rc
                  else '\nSTOPPED (see above)')
            return rc
        return args.fn(args)
    except RuntimeError as exc:
        print(f'\nERROR: {exc}')
        return 2


if __name__ == '__main__':
    sys.exit(main())
