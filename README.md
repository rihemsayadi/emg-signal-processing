# EMG Signal Processing and Grip Force Analysis

![MATLAB](https://img.shields.io/badge/MATLAB-signal%20processing-blue) ![Coursework](https://img.shields.io/badge/UBC-BMEG%20230-blue) ![Focus](https://img.shields.io/badge/Focus-Biomedical%20signals-teal)

MATLAB project developed from scratch for BMEG 230 (Biomechanics) at the University of British Columbia. The experiment was a group lab; my contribution focused on MATLAB signal processing, data analysis and results.

## Objective

Explore the relationship between forearm muscle electrical activity and grip force, and estimate the delay between electrical activation and mechanical force production.

## Processing pipeline

```mermaid
flowchart TD
    A[Raw EMG] --> B[Mean removal]
    B --> C[20–450 Hz band-pass]
    C --> D[60 Hz notch]
    D --> E[Full-wave rectification]
    E --> F[5 Hz low-pass envelope]
    F --> G[Contraction and onset analysis]
    H[Grip force] --> G
    G --> I[Force–EMG regression]
```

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

## Results at a glance

### Muscle activation and grip force

![Left-arm EMG and force](figures/Lab4_Figure_1.png)

![Right-arm EMG and force](figures/Lab4_Figure_2.png)

### Electromechanical delay

| Left arm | Right arm |
| --- | --- |
| ![Left onset](figures/Lab4_Figure_3.png) | ![Right onset](figures/Lab4_Figure_4.png) |

### Force versus EMG amplitude

![Force–EMG regression](figures/Lab4_Figure_5.png)

## Repository structure

```text
emg_analysis.m    MATLAB analysis
 data/            Input recordings
 figures/         Original exported plots
 results/         Original contraction summaries
```

The contraction summaries are retained as original lab exports; they may reflect a different analysis revision from the figures.

## Running the analysis

Requires MATLAB with Signal Processing Toolbox. From the repository root, run `emg_analysis.m`. Place the original input CSV files in `data/` with names `leftarmdata_Lab4.csv` and `rightarmdata_lab4.csv`. Required columns are `ECG1` and `Grip Strength Sensor`. The script exports five PNG figures into `figures/`.
