# Adaptive-SPW (Strategy B)

Configure Python as described in the [main README](../README.md).
Edit `examples/test_adaptive_spw.m`.

## Select a material

Keep the startup lines and `cfg=struct`. Replace the default Si2 material block
(`cfg.structure_file` through `cfg.p`) with **one** block below.

### SG5: NaV4Bi13O30

```matlab
cfg.structure_file = fullfile(fileparts(repo_root),'Shared','structure', ...
    'test_sg5_natom192_NaV4Bi13O30_setup.m');
cfg.space_group = 5;
cfg.P = 0.5*[1 1 0; -1 1 0; 0 0 2];
cfg.p = [0 0 0];
```

### SG220: Cs5Ag4C8IN8

```matlab
cfg.structure_file = fullfile(fileparts(repo_root),'Shared','structure', ...
    'test_sg220_natom156_Cs5Ag4C8IN8_setup.m');
cfg.space_group = 220;
cfg.P = 0.5*[-1 1 1; 1 -1 1; 1 1 -1];
cfg.p = [0 0 0];
```

## Common settings

```matlab
cfg.python_executable = ''; % Use the environment selected by pyenv.
cfg.threads = 2;            % Adjust for your hardware.
cfg.cutoff = 30;            % Ha, shared by PW and adaptive SPW.
cfg.extra_bands = 0;        % Additional empty bands in both calculations.
```

`cfg.extra_bands` is a nonnegative integer; set it to your desired number of
empty bands, for example `10`. Strategy B does not use a pilot cutoff.

## Run

From the package root in a fresh MATLAB session:

```matlab
cd('Adaptive-SPW/examples');
test_adaptive_spw
```
