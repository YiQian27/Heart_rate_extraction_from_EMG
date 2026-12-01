# Heart rate and sleep analyses from mouse EMG

MATLAB code for detecting cardiac events in mouse EMG and analysing the resulting
heart-rate (HR) series during sleep. This repository contains **no reference
cardiac channel or paired-signal comparison code**. Raw recordings, animal
metadata, and generated results are not included.

## Requirements

- MATLAB R2024b or newer with Signal Processing Toolbox and Statistics and
  Machine Learning Toolbox.
- Optional: R with `lme4`, `lmerTest`, and `MuMIn` for the infraslow
  mixed-effects model.

## Input recordings

Copy `recordings.example.csv` to `recordings.csv` and edit the file paths.
Relative paths are resolved from this repository's root. Set
`include_analysis` to `1` for recordings that should enter sleep analyses.
Each MATLAB file requires the following variables:

| Variable | Description |
| --- | --- |
| `EMG`, `EMG_fs` | EMG samples and sampling rate in Hz. |
| `FullHypno` | One score per second: 1 = wake, 2 = NREM, 3 = REM. |
| `EEG`, `EEG_fs` | EEG samples and sampling rate in Hz for sigma analyses. |

The 10--200 Hz EMG filter requires an EMG sampling rate above 400 Hz. Input
recordings and `recordings.csv` are ignored by Git because they may contain
private data or local paths.

## Run

From MATLAB in the repository root:

```matlab
run_pipeline
```

For EMG R-peak and HR extraction alone, without EEG or sleep scoring:

```matlab
addpath('src')
E = get_emg_hr('example_mouse', false);
```

`E` contains R-peak times, a 10 Hz HR series, rejected intervals, and coverage.
The input file must still be listed in `recordings.csv`.

The complete pipeline writes the following files under `results/`:

| Analysis | Outputs | Main function |
| --- | --- | --- |
| LF and HF HR power in NREM/REM | `lf_hf_spectra.csv`, `lf_hf_band_power.csv` | `src/lf_hf_power.m` |
| VLF HR power in NREM including microarousals | `vlf_spectra.csv`, `vlf_band_power.csv`, `vlf_support.csv` | `src/vlf_infraslow_sigma.m` |
| Infraslow HR and EEG sigma power | `infraslow_spectra.csv`, `infraslow_bouts.csv`, `infraslow_within_mouse.csv` | `src/vlf_infraslow_sigma.m` |
| Sigma--HR cross-correlation | `sigma_hr_xcorr.csv`, `sigma_hr_xcorr_qc.csv` | `src/sigma_hr_xcorr.m` |

To fit the optional mixed-effects association of infraslow HR and sigma power
after running MATLAB:

```bash
Rscript r/infraslow_lmm.R
```

## Key analysis settings

- EMG R peaks: Chebyshev type II 10--200 Hz preprocessing; non-overlapping
  3 s detection windows; muscle-activity and prominence-dominance quality gates.
- LF/HF: 20 s Hamming-tapered Welch windows with 50% overlap. LF is
  0.152--1.24 Hz and HF is 1.24--3 Hz. The nominal resolution is 0.05 Hz;
  zero-padding gives a 0.005 Hz evaluation grid.
- VLF: NREM episodes including wake microarousals shorter than 15 s, at least
  120 s long. Frequency-adaptive Welch windows use
  `W(f) = max(120 s, 2/f)`; band power integrates 0.01--0.152 Hz.
- Infraslow HR and sigma: fifth-order detrending within each episode, with
  0.01--0.02 Hz band power calculated only where a 200 s window fits.
- Sigma--HR cross-correlation: accepted episodes are at least 60 s long;
  curves span +/-30 s. The recording-level inclusion flag requires at least
  ten accepted episodes of at least 240 s.

The EMG detector and Welch helper can be exercised without animal data:

```matlab
addpath('tests'); smoke_test
```

## Release notes

The detector is copied from the manuscript analysis. The sleep analyses were
adapted to use only EMG-derived HR; therefore their outputs are **not identical
to the manuscript's paired-signal comparison tables**. Quality gates are based
only on EMG. Missing or insufficient episodes are reported as missing values
or excluded by the stated gates, not silently replaced.

This repository does not yet include a license. Choose one before publishing
if you want to specify reuse permissions.
