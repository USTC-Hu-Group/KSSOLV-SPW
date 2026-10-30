# Pilot-SPW (Strategy A)

Configure Python as described in the [main README](../README.md).
Edit `examples/test_pilot_spw.m` and adjust `maxNumCompThreads` for your hardware.

## Select a material

Keep the startup lines that define `repo_root`. Replace the default Si2 input
block with the common settings and **one** material block below.

Common settings:

```matlab
energycutoff = 30;          % Final plane-wave cutoff, in Ha.
energycutoff_coarse = 5;    % Pilot cutoff, in Ha (Strategy A).
autokpts = [1 1 1 0 0 0];  % Gamma for SG14, SG157 and SG220.
```

### SG14: Sb9S4F39, 208 atoms

```matlab
structure_file = fullfile(fileparts(repo_root),'Shared','structure', ...
    'test_sg14_natom208_Sb9S4F39_setup.m');
space_group = 14;
P = eye(3);
p = [0 0 0];
```

### SG157: Na21S7Cl(O14F3)2, 189 atoms

```matlab
structure_file = fullfile(fileparts(repo_root),'Shared','structure', ...
    'test_sg157_natom189_Na21S7Cl_O14F3_2_setup.m');
space_group = 157;
P = eye(3);
p = [0 0 0];
```

### SG220: Cs5Ag4C8IN8, 156 atoms

```matlab
structure_file = fullfile(fileparts(repo_root),'Shared','structure', ...
    'test_sg220_natom156_Cs5Ag4C8IN8_setup.m');
space_group = 220;
P = 0.5*[-1 1 1; 1 -1 1; 1 1 -1];
p = [0 0 0];
```

### SG230: Zr6NCl15, 176 atoms, 2 x 2 x 2 k-point mesh

```matlab
structure_file = fullfile(fileparts(repo_root),'Shared','structure', ...
    'test_sg230_natom176_Zr6NCl15_1_setup.m');
space_group = 230;
P = 0.5*[-1 1 1; 1 -1 1; 1 1 -1];
p = [0 0 0];
autokpts = [2 2 2 0 0 0];
```

For this example, replace the common Gamma grid with the mesh above. It is used
for both pilot and final calculations. Keep the common cutoffs of 30 Ha and 5 Ha.

## Run

From the package root in a fresh MATLAB session:

```matlab
cd('Pilot-SPW/examples');
test_pilot_spw
```
