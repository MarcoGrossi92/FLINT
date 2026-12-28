# The mechanism contract

A compiled routine has its species and reactions fixed in the source. If the tables loaded at run time are for another
version of the mechanism, the routine would read the wrong species without any error. To prevent this, FLINT keeps a record
of what each routine expects, and `Assign_Mechanism` checks the loaded data against it.

You need this page if you add a mechanism by hand, or if you write a program that produces FLINT tables. If you use
`yaml2flint`, it takes care of the record.

## The rules

**Species.** The first species loaded must be those of the routine, in the same order. Species after them are accepted and
stay inert. The compiled routine doesn't count them as third bodies, while the general procedure does if their efficiency
is not zero.

**How species are compared.** Two species match if they have the same elements, as given in `composition.txt`. The name must
match too in a generated routine, or when two species of the routine have the same elements. This lets a hand-written
routine accept a modified species under another name, such as `H2ONassini` for `H2O`.

If there is no `composition.txt`, FLINT compares the molecular weight, within 0.05 kg/kmol, and requires the loaded name to
begin with the expected one. The weight alone can't tell CO from N2.

**Reactions.** The number of reactions of each type must be the same.

**When the check runs.** It runs in `Assign_Mechanism` if the data are already loaded, otherwise at the first call of
`chemistry_source` or `chemistry_jacobian`. If several OpenMP threads make that first call together, one checks while the
others wait. For this, FLINT must be compiled with the OpenMP flag; the CMake option `USE_OPENMP` doesn't add it. Without the
flag, each thread may repeat the check, and the result is the same.

A name without a compiled routine is not checked.

## Adding a record

The records are in `src/lib/Lib_ChemMech/mechanism_contract.json`. After you add a routine there, write its record, then run:

```bash
python3 utils/mechanism_contract.py --fingerprints   # fill in what can be read from the routine
python3 utils/mechanism_contract.py                  # write src/lib/Lib_Chemistry_contract.f90
python3 utils/mechanism_contract.py --check          # check that everything agrees
```

Don't edit `Lib_Chemistry_contract.f90` yourself. The test `chemistry/contract` runs `--check` and fails if the file, the
records and the routines don't agree.

External mechanisms have the same records, in `FLINT/mechanism_contract.json` of their family.

## The contract file

A program that writes FLINT tables can read this file to check its species and reactions, without reading any Fortran. At
the top level, `schema` describes the format, `origin` says how the records are made, and `cases` has one record for each
mechanism name.

| Field | Content |
|---|---|
| `routine`, `file` | The subroutine and its source file |
| `kind` | `generated` or `hand-written` |
| `ns` | Number of species |
| `nrc` | Number of reactions of each type: `arrhenius`, `troe`, `lindemann` and, if there are any, `plog`, `sri` and `chebyshev` |
| `species` | The species in order: `slot` (from 1), `name`, `composition` and, optionally, `weight` in kg/kmol |
| `tables_used` | Whether the routine reads the rate tables |
| `zeroes_omegadot` | Whether the routine sets all source terms to zero first, so that additional species get zero |
| `jacobian` | The routine of the analytical Jacobian, or `null` |
| `source` | Where the record comes from |
| `n_reactions` | Number of reactions. Generated routines only |
| `fingerprint` | The structure of every reaction. Generated routines only |

### The fingerprint

The fingerprint has three parts: `{"M": [...], "reactions": {...}, "omegadot": {...}}`.

`M` lists the different sets of third-body efficiencies. Each set is a list of `[efficiency, [slots]]`. For example,
`M=sum(coi(1:12))` becomes `[[1.0, [1, 2, ..., 12]]]`. Species with zero efficiency are left out.

`reactions` has one entry per reaction. The key is the number `n` in the comment `! reac n.` of the source, and the value is
`{"eq": <equation>, "f": <forward rate>, "b": <reverse rate>}`. Each rate has:

| Field | Content |
|---|---|
| `tab` | The table it reads, as `[<type>, <index>]`. For `arrhenius` the index is the column, for the other types the number of the reaction within its table |
| `fac` | How many times each concentration appears, as `{"<slot>": <count>}` |
| `usesM` | Whether the rate is multiplied by the third-body concentration |
| `Mi` | Which set of `M` the reaction uses, counting from 0. Missing if it uses none |

`omegadot` gives the net coefficient of each species in each reaction, as `{"<slot>": {"<n>": <products minus reactants>}}`.
Zero coefficients are left out.
