# KSSOLV-SPW

Code for checking the pilot-based SPW (Strategy A) and adaptive SPW (Strategy B)
calculations described in the article.

```text
Pilot-SPW/          Strategy A
Adaptive-SPW/       Strategy B
Shared/structure/  Benchmark structures and a small Si2 example
Shared/ppdata/     Pseudopotentials
```

## Requirements

MATLAB and Python with `pymatgen` and its dependencies, including NumPy, SciPy
and spglib, are required. Pymatgen determines the symmetry operations for IBZ
construction and charge-density symmetrization. The examples use the included
BCS irrep tables.

Select your Python environment in MATLAB:

```matlab
pyenv('Version','/path/to/python/environment/bin/python');
```

## Run a test

Start a fresh MATLAB session for each strategy. From the package root, select
one of the following:

```matlab
cd('Pilot-SPW/examples');
test_pilot_spw
```

or

```matlab
cd('Adaptive-SPW/examples');
test_adaptive_spw
```

Both scripts initially select Si2. For the article examples, copy the material
settings from the corresponding instructions:

- [Strategy A: SG14, SG157, SG220 and SG230](Pilot-SPW/README.md)
- [Strategy B: SG5 and SG220](Adaptive-SPW/README.md)

Adjust the thread count for your hardware. The scripts initialize their own
paths; do not add the entire package with `genpath`.

The [benchmark input index](Shared/BENCHMARK_INPUTS.md) lists the other supplied
structures.

The original pilot-only version is preserved under the [original-pilot-spw](https://github.com/USTC-Hu-Group/KSSOLV-SPW/tree/original-pilot-spw) tag.

## License

See [LICENSE](LICENSE) and [third-party notices](THIRD_PARTY_NOTICES.md).
