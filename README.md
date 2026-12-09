# EMG Signal Processing and Grip Force Analysis

MATLAB project developed from scratch for BMEG 230 (Biomechanics) at the University of British Columbia. The experiment was a group lab; my contribution focused on MATLAB signal processing, data analysis and results.

## Objective

Explore the relationship between forearm muscle electrical activity and grip force, and estimate the delay between electrical activation and mechanical force production.

## Processing pipeline

- Import EMG and grip-force recordings sampled at 2,000 Hz.
- Temporarily interpolate missing samples for filtering and mask those samples afterward.
- Remove the EMG mean and apply a Butterworth band-pass filter (20–450 Hz).
- Apply a 60 Hz IIR notch filter (2 Hz nominal bandwidth).
- Full-wave rectify and low-pass filter at 5 Hz to obtain the EMG envelope.
- Detect contractions using force thresholds and minimum duration.
- Estimate onset delay and fit linear models of mean force versus mean EMG envelope amplitude.

## Original experimental results

| Metric | Left arm | Right arm |
|---|---:|---:|
| EMG-to-force onset delay | 108.5 ms | 57.0 ms |
| Force–EMG regression slope | 589.93 | 545.34 |

These values are from the supplied original figures, not a fresh execution of the repository script. The relationship is positive in this experiment but should not be generalized from the limited number of contractions.

## Running the analysis

Requires MATLAB with Signal Processing Toolbox. From the repository root, run `emg_analysis.m`. Place the original input CSV files in `data/` with names `leftarmdata_Lab4.csv` and `rightarmdata_lab4.csv`. Required columns are `ECG1` and `Grip Strength Sensor`. The script exports five PNG figures into `figures/`.

## Limitations

The right-arm recording has missing samples and an initial force spike. Interpolation can affect nearby filtered samples, and the spike may affect contraction detection and onset estimation. Onset estimates also depend on threshold choice and zero-phase filtering. The original figures and older contraction summary CSVs are not necessarily outputs of the same processing revision. The analysis has not been rerun in MATLAB for this repository; reported results are historical, not independently reproduced.

This repository is coursework, not a clinically validated system.
