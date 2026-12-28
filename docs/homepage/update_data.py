#!/usr/bin/env python3
"""Write docs/javascripts/home-data.json, the numbers of the figures of the documentation's homepage (docs/index.md).

  python3 docs/homepage/update_data.py                 (needs numpy and scipy)

All of them are results of FLINT, of Cantera or tables of the repository:

  ignition     docs/homepage/ignition-GRI-3.0.dat    the batch case GRI-3.0, FLINT and Cantera
  equilibrium  docs/homepage/equilibrium-ZK.dat      written by test-CEA; Cantera: test/equilibrium/reference/ZK.dat
  properties   database/ZK/thermo.dat                cp of the species
  rates        database/ZK/chemistry-Arrhenius.dat, the reactions of RATES
  cost         docs/verification/timings.csv         the public mechanisms
  Jacobian     docs/homepage/jacobian-ZK.dat         written by jacobian.f90, with an installed FLINT:

    cmake -S docs/homepage -B build-homepage -DCMAKE_PREFIX_PATH=<where FLINT is installed>
    cmake --build build-homepage
    build-homepage/jacobian database/ZK/ 2e-3 5e5 1300 CH4 0.2 O2 0.8 > docs/homepage/jacobian-ZK.dat

The figures themselves, with the species and the reactions they name, are in docs/javascripts/home.js.
"""
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OUT = ROOT / "docs/javascripts/home-data.json"

IGNITION = ["CH4", "O2", "H2O"]
CP = ["CH4", "H2O", "CO2", "O2"]
RATES = ["H + O2 <=> O + OH", "OH + CO <=> H + CO2", "CH3 + O2 <=> O + CH3O", "O2 + CO <=> O + CO2"]


def digits(values, n=4):
    """Values with n significant digits, in a list"""
    return [float(f"{v:.{n}g}") for v in values]


def table(name):
    """Table with the names of its columns in the last line of comment: {name: values}"""
    lines = Path(name).read_text().splitlines()
    head = [l for l in lines if l.startswith("#")][-1].lstrip("# ").split()
    return dict(zip(head, np.loadtxt(name, ndmin=2).T))


def zones(name, skip):
    """The zones of a table of FLINT with one row per kelvin: (name of the zone, rows)"""
    text = Path(name).read_text()
    for part in text.split("ZONE T=")[1:]:
        head, _, *rows = part.splitlines()
        yield head.strip().strip('"'), np.array([r.split() for r in rows[::skip] if r.strip()], float)


def ignition():
    """FLINT's curves pass through its results, one every 6 microseconds, with a monotone cubic between them"""
    d = table(HERE / "ignition-GRI-3.0.dat")
    t = d["time_ms"]
    k = np.arange(len(t))
    c = np.union1d(k[::5], k[(t > 3.26) & (t < 3.31)])     # one Cantera point in 5, all of them in the jump
    x = np.linspace(t[0], t[-1], 251)

    def curve(v):
        return PchipInterpolator(t, v)(x)
    return {"t": digits(x), "T": digits(curve(d["T"]), 5), "Y": {s: digits(curve(d[s])) for s in IGNITION},
            "cantera": {"t": digits(t[c]), "T": digits(d["T_cantera"][c], 5),
                        "Y": {s: digits(d[f"{s}_cantera"][c]) for s in IGNITION}}}


def equilibrium():
    flint = table(HERE / "equilibrium-ZK.dat")
    ref = np.loadtxt(ROOT / "test/equilibrium/reference/ZK.dat")
    lo, hi = 0.4, 40
    k = (flint["of"] >= lo) & (flint["of"] <= hi)
    r = ref[(ref[:, 0] >= lo) & (ref[:, 0] <= hi)]
    r = r[:: max(1, len(r) // 22)]
    return {"of": digits(flint["of"][k][::4]), "T": digits(flint["T"][k][::4], 5),
            "cantera": {"of": digits(r[:, 0]), "T": digits(r[:, 1], 5)}}


def properties():
    out = {}
    for name, rows in zones(ROOT / "database/ZK/thermo.dat", 50):
        if name in CP:
            k = (rows[:, 0] >= 300) & (rows[:, 0] <= 3501)
            out.setdefault("T", rows[k, 0].tolist())
            out[name] = digits(rows[k, 1])
    return out


def rates():
    """The reactions A + B <=> C + D: their constants have the same units, m3/(kmol s)"""
    equations = re.findall(r"^\s*- equation: ([^#\n]*)", (ROOT / "database/ZK/ZK.yaml").read_text(), re.M)

    def order(side):
        return sum(int(m.group(1) or 1) for m in re.finditer(r"(?:^|\+)\s*(\d+(?=\s))?\s*[A-Z]\w*", side))
    kf = {int(n[len("Reaction"):]): rows for n, rows in zones(ROOT / "database/ZK/chemistry-Arrhenius.dat", 1)}
    x = np.linspace(0.3, 1.0, 36)                          # 1000 K / T
    out = []
    for i, eq in enumerate(equations, 1):
        left, right = eq.split("<=>")
        if eq.strip() in RATES and i in kf:
            assert order(left) == order(right) == 2, eq
            rows = kf[i]
            k = np.interp(1000 / x, rows[:, 0], rows[:, 1])
            if k.min() > 0:
                out.append({"eq": eq.strip(), "k": digits(np.log10(k))})
    return {"x": digits(x), "reactions": out}


def cost():
    rows = defaultdict(list)
    for r in csv.DictReader(open(ROOT / "docs/verification/timings.csv")):
        if r["run"].endswith("1e-5, 100 calls") and not r["case"].startswith("TSR"):    # TSR: not public
            rows[r["case"], int(r["species"])].append(r)
    out = []
    for (case, n), rr in sorted(rows.items(), key=lambda x: x[0][1]):
        item = {"case": case, "species": n, "machines": len(rr)}
        for s in ("general", "explicit", "jacobian"):
            v = [float(r[s]) for r in rr if r[s]]
            item[s] = digits([np.mean(v), min(v), max(v)], 3) if v else None
        out.append(item)
    return out


def jacobian():
    lines = (HERE / "jacobian-ZK.dat").read_text().splitlines()
    t, T = map(float, lines[0].split())
    J = np.loadtxt(lines[2:])
    return {"t": t, "T": round(T), "species": lines[1].split(), "J": [digits(r, 3) for r in J]}


if __name__ == "__main__":
    data = {f.__name__: f() for f in (ignition, properties, rates, equilibrium, jacobian, cost)}
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    print(f"{OUT.relative_to(ROOT)}: {OUT.stat().st_size / 1024:.0f} kB,", {k: len(json.dumps(v)) // 1024 for k, v in data.items()})
