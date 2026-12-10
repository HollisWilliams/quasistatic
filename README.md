Post-processing and figure generation code for:

H. Williams and S. Andres Galindo-Torres, Emergent equilibrium in the force statistics of quasi-static granular packings (submitted)

The simulation output is archived on Zenodo:

- **DOI (v1):** https://doi.org/10.5281/zenodo.25011897
- **All versions:** https://doi.org/10.5281/zenodo.25011896

The archive `simulation_data.tar` (~38 GB) contains the directory
`ttt_f04_kn2500/` with 2001 HDF5 frames (`t04s_b_bf_XXXX.h5`) and matching
XDMF metadata (`t04s_b_bf_XXXX.xmf`), plus logs and cached arrays. See the
`README.txt` inside the Zenodo record for the full contents.

**Expected layout.** Extract the archive so that `ttt_f04_kn2500/` is a
sibling of this repository:

```
parent/
├── quasistatic/            <- this repository
└── ttt_f04_kn2500/         <- extracted from simulation_data.tar
```

Scripts locate the data relative to their own location; set the
environment variable `TTT_DATA_DIR` to point elsewhere.

## Requirements

- MATLAB


## License

MIT — see [LICENSE](LICENSE). The archived data is released under CC BY 4.0.

## Citation

If you use this code, please cite the paper above and the archived dataset
(doi:10.5281/zenodo.25011897).
