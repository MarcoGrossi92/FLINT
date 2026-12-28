"""The routine in an external family of FLINT, with its record of the mechanism contract (docs/user/chemistry_routines.md)."""
import collections
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

from .mechanism import CLASSES, Refused
from .routine import generate

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def composition(sp):
    """Elements with their rounded counts, the comparison of the mechanism contract."""
    return {el.capitalize(): round(n) for el, n in sp.items() if round(n)}


def counts(mech):
    """The reactions per class; the first three are in every record"""
    return collections.OrderedDict((k, mech.counts[k]) for k in CLASSES if k in CLASSES[:3] or mech.counts[k])


def builtin_mismatch(mech, record):
    """Why the tables of mech do not fit a routine of FLINT (the rules of check_mechanism_contract), or None."""
    slots, species = record['species'], mech.gas.species()
    if len(species) < len(slots):
        return f'the routine has {len(slots)} species, the YAML {len(species)}'
    comps = [composition(sl['composition']) for sl in slots]
    for i, (sl, sp) in enumerate(zip(slots, species)):
        by_name = record['kind'] == 'generated' or comps.count(comps[i]) > 1
        if composition(sp.composition) != comps[i] or (by_name and sp.name != sl['name']):
            return f'species {i + 1} is {sl["name"]} in the routine, {sp.name} in the YAML'
    have, want = counts(mech), record['nrc']
    if any(have.get(k, 0) != want.get(k, 0) for k in CLASSES):
        return f'the routine has reactions {dict(want)}, the YAML {dict(have)}'
    return None


def contract_tool(external_dir, *args):
    """utils/mechanism_contract.py on the families of external_dir"""
    p = subprocess.run([sys.executable, os.path.join(ROOT, 'utils', 'mechanism_contract.py'), '--external-dir', external_dir, *args],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if p.returncode:
        raise Refused(f'mechanism contract: {p.stdout.strip()}')


def routine_name(name):
    return 'ytf_' + re.sub(r'\W', '_', name, flags=re.ASCII).lower()


def install(mech, external_dir, family, jacobian):
    """Generate the routine and add its record to the family; returns the path of the source.
    The family is prepared in a temporary folder and copied only after FLINT's own checks pass."""
    gas, name, routine = mech.gas, mech.name, routine_name(mech.name)
    if len(routine) > 40:
        raise Refused(f'the mechanism name {name!r} is too long for a Fortran routine: give a shorter one with --name')
    record = collections.OrderedDict([
        ('routine', routine), ('file', routine + '.f90'), ('kind', 'generated'), ('ns', gas.n_species), ('nrc', counts(mech)),
        ('species', [collections.OrderedDict([('slot', i), ('name', sp.name), ('composition', dict(sp.composition)),
                                              ('weight', round(w, 6))])
                     for i, (sp, w) in enumerate(zip(gas.species(), gas.molecular_weights), 1)]),
        ('jacobian', routine + '_jac' if jacobian else None),
        ('source', f'{os.path.basename(mech.path)}, utils/yaml2flint.py')])

    target = os.path.join(external_dir, family, 'FLINT')
    contract = os.path.join(target, 'mechanism_contract.json')
    J = collections.OrderedDict([('schema', 'FLINT mechanism contract v1 (docs/user/chemistry_routines.md)'),
                                 ('origin', 'written by utils/yaml2flint.py'), ('cases', collections.OrderedDict())])
    if os.path.isfile(contract):
        with open(contract) as f:
            J = json.load(f, object_pairs_hook=collections.OrderedDict)
    for other, c in J['cases'].items():
        if other != name and c['file'].lower() == record['file']:
            raise Refused(f'{name} and {other} of the family {family} give the same routine name {routine}: use another --name')
    if name not in J['cases'] and os.path.exists(os.path.join(target, 'src', record['file'])):
        raise Refused(f'{os.path.join(target, "src", record["file"])} exists and belongs to no mechanism of the family {family}')

    with tempfile.TemporaryDirectory(prefix='yaml2flint-') as tmp:
        # alone, for its fingerprint: --fingerprints rewrites the records of every family it sees
        alone = os.path.join(tmp, 'alone', family, 'FLINT')
        os.makedirs(os.path.join(alone, 'src'))
        source = os.path.join(alone, 'src', record['file'])
        generate(mech, source, routine, jacobian)
        with open(os.path.join(alone, 'mechanism_contract.json'), 'w') as f:
            json.dump({'cases': {name: record}}, f)
        contract_tool(os.path.join(tmp, 'alone'), '--fingerprints')
        with open(os.path.join(alone, 'mechanism_contract.json')) as f:
            J['cases'][name] = json.load(f, object_pairs_hook=collections.OrderedDict)['cases'][name]

        # with the other families, as the configure will see them: name collisions
        together = os.path.join(tmp, 'together')
        os.makedirs(os.path.join(together, family))
        for other in os.listdir(external_dir) if os.path.isdir(external_dir) else []:
            if other != family and os.path.isdir(os.path.join(external_dir, other)):
                os.symlink(os.path.join(os.path.abspath(external_dir), other), os.path.join(together, other))
        staged = os.path.join(together, family, 'FLINT')
        if os.path.isdir(os.path.join(target, 'src')):
            shutil.copytree(os.path.join(target, 'src'), os.path.join(staged, 'src'))
        else:
            os.makedirs(os.path.join(staged, 'src'))
        shutil.copy(source, os.path.join(staged, 'src'))
        with open(os.path.join(staged, 'mechanism_contract.json'), 'w') as f:
            json.dump(J, f, indent=1)
            f.write('\n')
        contract_tool(together, '--external-module', os.path.join(tmp, 'module.f90'))

        os.makedirs(os.path.join(target, 'src'), exist_ok=True)
        shutil.copyfile(source, os.path.join(target, 'src', record['file']))
        shutil.copyfile(os.path.join(staged, 'mechanism_contract.json'), contract)
    return os.path.join(target, 'src', record['file'])
