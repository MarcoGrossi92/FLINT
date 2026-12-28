"""The YAML file read by Cantera, and its reactions sorted into the rate classes of FLINT."""
import collections
import os

import cantera as ct

NAME_LEN = 32          # contract_str_len: a longer species name would be cut in the contract record

# the rate classes: each has its own table file, and its reactions are numbered from 1
CLASSES = ('arrhenius', 'troe', 'lindemann', 'plog', 'sri', 'chebyshev')
FALLOFF = ('troe', 'lindemann', 'sri')      # the third body is inside the rate
PRESSURE = ('plog', 'chebyshev')            # rates that are functions of T and p
# reaction type of Cantera (without 'three-body-') -> class
CLASS_OF = {
    'Arrhenius': 'arrhenius',
    'Blowers-Masel': 'arrhenius',           # its activation energy depends on T only: tabulated as kf(T)
    'falloff-Troe': 'troe',
    'falloff-Tsang': 'troe',                # Troe's F with another F_cent(T)
    'falloff-Lindemann': 'lindemann',
    'falloff-SRI': 'sri',
    'pressure-dependent-Arrhenius': 'plog',
    'Chebyshev': 'chebyshev',               # 'arrhenius' when it does not depend on pressure
}


class Refused(Exception):
    """A mechanism or a request that cannot be converted; the message is for the user."""


class Reaction:
    """A reaction of the mechanism as FLINT sees it."""

    def __init__(self, number, r):
        self.number = number                # from 1, in the mechanism
        self.index = 0                      # from 1, in its class (set by Mechanism)
        self.equation = r.equation
        self.type = r.reaction_type
        self.law = r.reaction_type[len('three-body-'):] if r.reaction_type.startswith('three-body-') else r.reaction_type
        self.kind = CLASS_OF.get(self.law)
        if self.law == 'Chebyshev' and r.rate.n_pressure == 1:
            self.kind = 'arrhenius'
        self.falloff = self.kind in FALLOFF
        self.pressure = self.kind in PRESSURE
        self.times_M = r.reaction_type.startswith('three-body-')   # the third body multiplies the rate
        self.third_body = r.third_body if self.falloff or self.times_M else None
        self.reactants = {sp: float(nu) for sp, nu in r.reactants.items()}
        self.products = {sp: float(nu) for sp, nu in r.products.items()}
        self.orders = {sp: float(o) for sp, o in r.orders.items()}   # the explicit ones
        self.reversible = r.reversible
        self.rate = r.rate

    @property
    def label(self):
        """The type written in chemistry-info.txt, from which read_chemistry takes the class"""
        if self.kind == 'chebyshev':
            return ('three-body-' if self.times_M else '') + 'pressure-dependent-Chebyshev'
        return 'falloff-Troe' if self.kind == 'troe' else self.type

    def forward_orders(self):
        """Exponents of the forward rate: the reactant coefficients, overridden by the explicit orders"""
        return {**self.reactants, **self.orders}

    def net(self):
        """Products minus reactants of every species involved"""
        return {sp: self.products.get(sp, 0.0) - self.reactants.get(sp, 0.0)
                for sp in list(self.reactants) + [p for p in self.products if p not in self.reactants]}


class Mechanism:
    def __init__(self, path, phase='', name=None):
        """The first phase of the file when phase is empty. Refuses what FLINT cannot represent."""
        if not os.path.isfile(path):
            raise Refused(f'{path}: no such file')
        try:
            self.gas = gas = ct.Solution(path, phase)
        except ct.CanteraError as e:
            raise Refused(f'Cantera cannot load {path}:\n{e}')
        if gas.thermo_model != 'ideal-gas':
            raise Refused(f'phase {gas.name} is {gas.thermo_model}: only ideal-gas phases are supported')
        self.path = path

        if name is None:
            # a generic phase name identifies no mechanism
            stem = os.path.splitext(os.path.basename(path))[0]
            name = stem if gas.name.strip().lower() in ('', 'gas') else gas.name
        self.name = ' '.join(name.split())
        if not self.name:
            raise Refused('the mechanism name is empty: give one with --name')

        self.species = list(gas.species_names)
        self.slot = {s: i for i, s in enumerate(self.species, 1)}
        long_names = [s for s in self.species if len(s) > NAME_LEN]
        if long_names:
            raise Refused(f'species names longer than {NAME_LEN} characters: {", ".join(long_names)}')

        self.reactions = [Reaction(i, r) for i, r in enumerate(gas.reactions(), 1)]
        bad = [f'{r.number} ({r.equation}; {r.type})' for r in self.reactions if r.kind is None]
        if bad:
            raise Refused(f'{len(bad)} reactions have a type FLINT does not support (supported: {", ".join(CLASS_OF)}):\n  '
                          + '\n  '.join(bad))
        self.counts = collections.Counter()
        for r in self.reactions:
            self.counts[r.kind] += 1
            r.index = self.counts[r.kind]
