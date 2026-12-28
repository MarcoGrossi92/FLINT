# User guide

This guide is for people who want to use FLINT in their own program, usually a flow solver. If you have never used FLINT,
start with the [Quick start](../getting-started/quick-start.md).

**Writing the code**

- [Using the library](using.md): how to compute properties, source terms and equilibrium
- [Examples](examples.md): two complete programs, a reactor and an equilibrium calculation
- [FLINT in a CMake project](cmake.md): how to link FLINT to your solver
- [API reference](api.md): every procedure, with its arguments and return codes

**Choosing and preparing a mechanism**

- [Available mechanisms](database.md): what FLINT ships with, and which one to choose
- [From a YAML mechanism](input/yaml.md): how to use your own mechanism
- [Compiled routines](chemistry_routines.md): how to get the best speed, and what FLINT checks for you
- [Native format](input/native.md): what is inside each input file

The equations are in [Theory](../theory/index.md).
