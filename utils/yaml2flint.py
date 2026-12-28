#!/usr/bin/env python3
"""From a Cantera YAML mechanism to everything FLINT needs to run it: the native input files, the compiled chemistry
routine and its analytical Jacobian.

  python3 utils/yaml2flint.py mech.yaml                   # input files in INPUT/, routine in database/external/generated/
  python3 utils/yaml2flint.py mech.yaml --jacobian        # the same, with the analytical Jacobian
  python3 utils/yaml2flint.py mech.yaml --no-routine      # input files only: FLINT runs its general procedure
  python3 utils/yaml2flint.py mech.yaml --no-input        # routine only
  python3 utils/yaml2flint.py mech.yaml --no-input --source my_mech.f90   # routine into a file, not hooked

Input files (docs/user/input/native.md), on a 1 K grid from Tmin to Tmax:
  phase.txt, composition.txt, thermo.dat, transport.dat (when the YAML has transport data), diffusion.dat (--diffusion),
  chemistry-info.txt, chemistry-{Arrhenius,Troe,Lindemann,SRI,Plog,Chebyshev}.dat (those the mechanism needs)

Routine: written with its record of the mechanism contract into the external family database/external/<family>/FLINT
(database/external/README.md). The next build of FLINT compiles it and Assign_Mechanism selects it by the mechanism
name, line 1 of chemistry-info.txt. No source of FLINT changes.

Outside the temperature range of a species' polynomials cp is held at its value at the bound, and h and s follow from
it; the equilibrium constants come from those same h and s. Transport properties continue there with the power law of T
that they have at the bound. Outside the range of its fit a Chebyshev rate continues
with the Arrhenius law it has at the bound in temperature, and is held at the bound in pressure.

The code is in utils/yaml2flint_lib. Needs Python >= 3.8 with numpy and cantera >= 3.0.
"""
import argparse
import json
import os
import shutil
import sys
import tempfile

try:
    import numpy as np
    import cantera  # noqa: F401
except ImportError as e:
    sys.exit(f'[ERROR] yaml2flint: {e}: this script needs numpy and cantera >= 3.0 (e.g. conda install -c conda-forge cantera)')

sys.dont_write_bytecode = True   # no __pycache__ in utils/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from yaml2flint_lib import install, routine, tables  # noqa: E402
from yaml2flint_lib.mechanism import Mechanism, Refused  # noqa: E402

ROOT = install.ROOT


def convert(args):
    if not 1 <= args.Tmin < args.Tmax:
        raise Refused('the temperature range needs 1 <= Tmin < Tmax')
    if not all(c.isalnum() or c in '_-' for c in args.family) or not args.family:
        raise Refused('--family takes letters, digits, _ and -')
    present = [f for f in tables.INPUT_FILES if os.path.exists(os.path.join(args.output, f))] if args.input else []
    if present and not args.force:
        raise Refused(f'{args.output} holds FLINT input files already ({", ".join(present)}): '
                      'choose another folder with -o, or replace them with --force')
    if args.source and os.path.exists(args.source) and not args.force:
        raise Refused(f'{args.source} exists: replace it with --force')

    mech = Mechanism(args.yaml, args.phase, args.name)
    name, nr = mech.name, len(mech.reactions)
    print(f'{name}: {len(mech.species)} species, {nr} reactions')
    if args.routine and not args.input and not nr:
        raise Refused('the mechanism has no reactions: there is no routine to write')

    # A name FLINT hooks runs FLINT's routine whatever the YAML says: the tables must fit it
    builtin = None
    if nr and not args.source:
        with open(os.path.join(ROOT, 'src', 'lib', 'Lib_ChemMech', 'mechanism_contract.json')) as f:
            builtin = json.load(f)['cases'].get(name)
    if builtin:
        if not args.input:
            raise Refused(f'{name} is a mechanism of FLINT, with its own routine {builtin["routine"]}: give another name with --name')
        why = install.builtin_mismatch(mech, builtin)
        if why:
            raise Refused(f'{name} is a mechanism of FLINT and its routine {builtin["routine"]} does not match this YAML '
                          f'({why}): give the mechanism another name with --name')

    # everything in a temporary folder first: a refusal leaves the output folder and the family as they were
    written, no_transport, source = [], None, None
    with tempfile.TemporaryDirectory(prefix='yaml2flint-') as tmp:
        if args.input:
            os.mkdir(os.path.join(tmp, 'input'))
            T = np.arange(args.Tmin, args.Tmax + 1, dtype=float)
            no_transport = tables.write(mech, os.path.join(tmp, 'input'), T, args.transport, args.diffusion)
            written = sorted(os.listdir(os.path.join(tmp, 'input')))
        if nr and args.source:
            routine.generate(mech, os.path.join(tmp, 'routine.f90'), args.routine_name or install.routine_name(name), args.jacobian)
            os.makedirs(os.path.dirname(os.path.abspath(args.source)), exist_ok=True)
            shutil.copyfile(os.path.join(tmp, 'routine.f90'), args.source)
        elif nr and args.routine and not builtin:
            source = install.install(mech, args.external_dir, args.family, args.jacobian)
        if args.input:
            os.makedirs(args.output, exist_ok=True)
            for f in present:
                os.remove(os.path.join(args.output, f))
            for f in written:
                shutil.move(os.path.join(tmp, 'input', f), os.path.join(args.output, f))

    if args.input:
        print(f'Input files, {args.Tmin}-{args.Tmax} K, in {args.output}: {", ".join(written)}')
    if no_transport:
        print(f'[WARNING] transport.dat not written: {no_transport}')
    if builtin:
        print(f'[WARNING] {name} is a mechanism of FLINT: Assign_Mechanism selects its routine {builtin["routine"]}, with the rate '
              'laws coded there. For a routine generated from this YAML give another name with --name')
    elif args.source and nr:
        print(f'Routine: {args.source} (not hooked)')
    elif source:
        print(f'Routine: {source}\nBuild FLINT again to compile it (cmake --build <build folder>): '
              f"Assign_Mechanism('{name}') then selects it")
        if os.path.abspath(args.external_dir) != os.path.join(ROOT, 'database', 'external'):
            print(f'Configure FLINT with -DFLINT_EXTERNAL_DIR={os.path.abspath(args.external_dir)}')
    elif nr:
        print(f'No routine written: unless the build already has one for {name}, FLINT runs its general procedure')


def main(argv=None):
    p = argparse.ArgumentParser(description='Write the FLINT input files, the FLINT chemistry routine and its Jacobian from a Cantera YAML mechanism.')
    p.add_argument('yaml', help='Cantera YAML file')
    p.add_argument('--name', help='mechanism name, line 1 of chemistry-info.txt (default: the phase name, or the file name if the phase is called gas)')
    p.add_argument('--phase', default='', help='phase of the YAML file (default: the first one)')
    p.add_argument('--force', action='store_true', help='replace the FLINT input files that the folder holds (and the file of --source)')
    g = p.add_argument_group('input files')
    g.add_argument('--no-input', dest='input', action='store_false', help='do not write them')
    g.add_argument('-o', '--output', default='INPUT', metavar='DIR', help='their folder (default: INPUT)')
    g.add_argument('--Tmin', type=int, default=1, metavar='K', help='first temperature of the tables (default: 1)')
    g.add_argument('--Tmax', type=int, default=5000, metavar='K', help='last temperature of the tables (default: 5000): FLINT cannot integrate above it, '
                        'and the flame of a global mechanism without dissociation can get there')
    g.add_argument('--no-transport', dest='transport', action='store_false', help='do not write transport.dat')
    g.add_argument('--diffusion', action='store_true', help='write diffusion.dat too (one table per pair of species)')
    g = p.add_argument_group('routine')
    g.add_argument('--no-routine', dest='routine', action='store_false', help='do not write it')
    g.add_argument('--jacobian', action='store_true', help='add the analytical Jacobian')
    g.add_argument('--family', default='generated', help='external family that takes the routine (default: generated)')
    g.add_argument('--external-dir', default=os.path.join(ROOT, 'database', 'external'), metavar='DIR',
                   help='folder of the external families (default: database/external of FLINT)')
    g.add_argument('--source', metavar='FILE', help='write the Fortran source into FILE instead, without hooking it')
    g.add_argument('--routine-name', metavar='NAME', help='name of the subroutine in FILE (default: ytf_<name>); only with --source')
    args = p.parse_args(argv)
    if args.diffusion and not (args.transport and args.input):
        p.error('--diffusion needs the input files and the transport data: drop --no-input, --no-transport')
    if not args.input and not args.routine:
        p.error('--no-input and --no-routine leave nothing to write')
    if not args.routine and (args.jacobian or args.source):
        p.error('--jacobian and --source need the routine: drop --no-routine')
    if args.routine_name and not args.source:
        p.error('--routine-name goes with --source')
    try:
        convert(args)
    except Refused as e:
        print(f'[ERROR] yaml2flint: {e}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
