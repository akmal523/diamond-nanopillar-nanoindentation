# Nanoindentation of a diamond nanopillar

Molecular dynamics (LAMMPS, AIREBO potential) of a spherical indenter pressed into a diamond nanopillar at 300 K and 1000 K, to compare how temperature changes the deformation and failure of nanoscale diamond. University project report included.

## Setup

- Spherical indenter, R = 5 A, k = 2 eV/A^3, speed 0.1 A/ps, 500 ps (1 fs timestep)
- NVT (Nose-Hoover), periodic in x and y, free surface in z
- Two runs: 300 K and 1000 K

## Results

- 300 K: abrupt load drops, brittle failure of the pillar.
- 1000 K: smoother load curve and plastic deformation.
- Figures and data files are described in [results/RESULTS.md](results/RESULTS.md); the full write-up is in `report/`.

## Quick start

```bash
conda env create -f environment.yml
conda activate diamond-nanopillar-md
lmp -in lammps/in.relax                       # minimise and equilibrate
lmp -in lammps/in.indent.300K                 # indentation runs
lmp -in lammps/in.indent.1000K
python scripts/compr_analysis.py              # load-depth, hardness, pop-in, stiffness
python scripts/plot_main.py                   # 300 K vs 1000 K comparison
```

Run the scripts in the folder that holds the LAMMPS logs and `force_evolution_*.dat` files. `scripts/crack_analysis.py` and `scripts/add_indenter_to_dump.py` need the dump files (for OVITO).

## Layout

```
lammps/       input scripts (relax, nvt, indent at 300 K and 1000 K)
structures/   initial pillar and bulk diamond (atomsk)
potentials/   CH.airebo
scripts/      post-processing
results/      description of figures and data
report/       project report
```

## References

- S. J. Stuart, A. B. Tutein, J. A. Harrison, J. Chem. Phys. 112, 6472 (2000): AIREBO potential.

## License

No license file yet.
