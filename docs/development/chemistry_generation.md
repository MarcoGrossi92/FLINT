# Chemistry Code Generation

FLINT includes a chemistry code generation tool that converts chemical mechanism files into optimized, standalone source code for reaction kinetics.

The generation process provides a Fortran chemistry source subroutine compatible with FLINT starting from a Cantera YAML mechanism. Given a mechanism name, it parses the corresponding YAML file using Cantera’s Python API and writes a Fortran module implementing the species source terms for that mechanism.

This procedure has the same objective of [KinetiX](https://github.com/bogdandanciu/KinetiX).

---

## Functionality

The script:

* Reads a Cantera YAML mechanism (`<mech>.yaml`)
* Extracts:

  * Species list
  * Reaction list
  * Stoichiometric coefficients
  * Third-body efficiencies
  * Falloff parameters (Lindemann and Troe)
* Generates a Fortran module:
  ```
  <mech>_mod
  ```
  containing a subroutine:
  ```
  subroutine <mech>(roi, temp, omegadot)
  ```

The resulting subroutine:

* Converts species densities to molar concentrations
* Evaluates forward and backward reaction rates
* Handles:

  * Elementary Arrhenius reactions
  * Three-body Arrhenius reactions
  * Lindemann falloff reactions
  * Troe falloff reactions
* Computes species mass production rates

---

## Supported Reaction Types

The following Cantera reaction types are supported (any other type raises an error):

* `Arrhenius`
* `three-body-Arrhenius`
* `falloff-Lindemann`
* `falloff-Troe`
* `pressure-dependent-Arrhenius` (PLOG)

Additional features:

* **Irreversibility** is read from `reaction.reversible` in the YAML: irreversible reactions emit no reverse rate term (`prodb`) and do not read backward rate tables.
* **Explicit forward reaction orders** (`reaction.orders`) are embedded directly via `FLINT_Lib_Chemistry_data::pow_order`, including negative orders (zero concentration yields zero rate, matching Cantera 3.x), non-reactant species, and explicit `0` orders overriding reactant stoichiometry. Orders on `falloff-Troe` and `falloff-Lindemann` reactions are rejected, matching `read_chemistry`.
* **Fractional stoichiometric coefficients** (e.g. `0.5`, `1.5`, `0.001`) are preserved in exact double precision (`real(8)`) for both concentration exponents and net stoichiometric sums.
* **Third-body efficiencies** honor `third_body.default_efficiency` (including specific colliders with `default_efficiency = 0`) across `three-body-Arrhenius`, `falloff-Troe`, and `falloff-Lindemann`, using a compact `sum(coi(1:ns_r))` plus delta-term form.
* **PLOG reactions** compute the ideal-gas mixture pressure $p = R_u T \sum_{i=1}^{N_s} c_i$ once per call (clamping to the lowest pressure level when $p \le 0$) and call `f_k_plog`.
* **Duplicate reactions** each retain their own reaction index, table index, and contribution to `omegadot`.
* **Large mechanisms**: species source accumulations `omegadot(i)` are emitted in chunks of 6 terms per statement to avoid Fortran continuation-line limits.

---

## Input and Output

**Input**

* YAML mechanism file (`<mech>.yaml` or an explicit path):
  ```bash
  python3 utils/YTF.py <mech>
  python3 utils/YTF.py path/to/mech.yaml -o path/to/out.f90 --name my_mech
  python3 utils/YTF.py path/to/mech.yaml -o path/to/out.f90 --name my_mech --jacobian
  ```

**Output**

* Fortran source file (`<mech>.f90` by default, or the `-o` / `--output` path).
* With `--jacobian`, the module also contains `subroutine <mech>_jac(roi, temp, dwdr, dwdT)` matching the `chemjac_if` interface of `FLINT_Lib_Chemistry_wdot`. It evaluates the exact analytical derivatives $\partial\dot\omega_i/\partial\rho_j$ and $\partial\dot\omega_i/\partial T$ of `<mech>` (same rate tables and linear $T$ interpolation) across all supported reaction types: elementary Arrhenius, three-body with efficiencies, Troe (including the broadening factor $F(P_r, F_\text{cent})$) and Lindemann falloff, PLOG (including $\partial\ln k/\partial\ln p$ on all species and $T$), explicit orders via `dpow_order`, fractional stoichiometry, and irreversible reactions. For large mechanisms ($> 200$ reactions), the Jacobian is split into private module block subroutines to keep compiler optimization fast.

---

## Generated Fortran Interface

```fortran
subroutine <mech>(roi, temp, omegadot)
  real(8), intent(inout) :: roi(ns)      ! species densities [kg/m^3]
  real(8), intent(in)    :: temp         ! temperature [K]
  real(8), intent(out)   :: omegadot(ns) ! species source terms [kg/m^3/s]
end subroutine

! Emitted when --jacobian is passed:
subroutine <mech>_jac(roi, temp, dwdr, dwdT)
  real(8), intent(in)  :: roi(ns), temp  ! species densities [kg/m^3], temperature [K]
  real(8), intent(out) :: dwdr(ns, ns)   ! d omegadot_i / d rho_j [1/s]
  real(8), intent(out) :: dwdT(ns)       ! d omegadot_i / d T [kg/(m^3 s K)]
end subroutine
```

The generated code depends on the following FLINT modules:

* `FLINT_Lib_Thermodynamic`
* `FLINT_Lib_Chemistry_data`
* `FLINT_Lib_Chemistry_falloff` (when the mechanism contains falloff or PLOG reactions)

---

## Limitations and Caveats

* The script assumes:

  * Consistent species ordering between FLINT and Cantera (trailing inert species in FLINT remain zeroed)
  * Ideal-gas thermodynamics
* The script has been lightly tested only on mechanisms already included in FLINT
* Error handling is minimal
* The generated code has not been formally verified for all edge cases

⚠️ **Use at your own risk**: this tool is intended primarily for developer use and internal mechanism generation.

---

## Development History

* Initial prototype by [Marco Fabiani](https://github.com/marcofabiani)
* Refactored and adapted for the FLINT workspace by [Marco Grossi](https://github.com/MarcoGrossi92)

---
