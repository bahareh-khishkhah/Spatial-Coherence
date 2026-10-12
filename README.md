# Spatial Similarity and Sparse Sensing of Photoacoustic Linear Arrays

**Independent research code for the spatial-coherence project** (not a second copy of the FFT/STFT + adaptive-filtering manuscript).

The main result is frequency-band-dependent *spatial similarity* and a controlled sensor-subset interpolation comparison. The code analyzes 256 sensor pressure traces and generates six figures, CSV reports and a MATLAB results file.

## Installation / quick start

- MATLAB R2019b or newer; **base MATLAB only**. No k-Wave toolbox is needed to process the supplied recorded CSV.
- Copy `sensor_data_Linear_Top.csv` into `data/`. Alternatively, put `raw_sensor_data_Linear_Top.csv` there; the driver accepts either name. These filenames are **not assumed to have identical contents**; compare file hashes first if reporting the stored reference numbers.
- Open MATLAB with this folder as the current directory and type:

```matlab
run_all
```

- The script writes `results/figures/Fig1...Fig6`, `results/per_sensor_features.csv`, `results/coherence_vs_distance.csv`, `results/adjacent_sensor_lags.csv`, `results/subset_comparison.csv`, and `results/paper_results_snippet.txt`.
- Run tests on the **reference dataset**:

```matlab
addpath('tests');
test_synthetic;        % synthetic smoke test only
% For exact reference CSV only (see hash below):
test_reference_values;
```

## Input / provenance

Reference analyses used **`sensor_data_Linear_Top.csv`**, 256 rows × 1207 time samples, SHA-256:
`fae1c035257ecdf9b221c4a7146c0803ff40ed58afc959d4f616300b4321fe16`.

The previous FFT/STFT + adaptive-BPF articles used `raw_sensor_data_Linear_Top.csv` according to the researcher. The two filenames should not automatically be treated as byte-identical. If the original raw file differs, rerun all analyses and report the new values.

The sampling frequency 50 MHz is **inferred** from `dx=0.1 mm`, `c=1500 m/s`, and default k-Wave `CFL=0.3`; the CSV alone does not include its sampling interval. Validate `dt` from the original k-Wave script.

## Exact mathematical definitions

- Mean-remove each sensor's pressure trace.
- FFT: whole-record Hann window; bins 0.1–7.5 MHz for features.
- Three **band-integrated cross-spectral similarities**: 0.1–0.8, 0.8–1.8, and 1.8–3.5 MHz:

  `S_B(i,j)=abs(sum_B(F_i*conj(F_j)))/sqrt(sum_B(abs(F_i)^2)*sum_B(abs(F_j)^2))`.

This is a descriptive **band-integrated similarity**, **not** Welch magnitude-squared coherence. A single unsmoothed single-trial periodogram yields trivially unit coherence at each frequency, so that estimator is not used.

- Mean similarity vs sensor separation is computed along matrix diagonals. The first separation where it falls below 0.5 is a dataset-specific operational threshold, **not a medium constant**.
- Sensor subsets: 32, 64, 128 and 256; uniform, retrospective similarity-diversity greedy selection, and **100 exactly frozen random permutations** from `tests/fixed_random_permutations.csv`.
- The error is the relative Frobenius error on **held-out sensor pressure traces**, obtained by linear interpolation across the sensor index. It is **not photoacoustic image-reconstruction error**. The greedy selector uses the full recorded array to choose channels, so it is retrospective/oracle analysis only.

## Validated independent Python reference values

These are reference values from a separate Python calculation on the reference CSV. **MATLAB execution has not been verified here**; compare with `test_reference_values` on your MATLAB installation.

| Band (MHz) | Fraction of one-sided windowed power | First mean similarity below 0.5 |
| --- | ---: | ---: |
| 0.1–0.8 | 43.53% | 18 sensors |
| 0.8–1.8 | 33.99% | 12 sensors |
| 1.8–3.5 | 9.59% | 12 sensors |

| Sensors kept | Uniform | Similarity-diversity | Random mean (100) |
|---|---:|---:|---:|
|32|0.5423|0.6142|0.9121|
|64|0.2386|0.3594|0.5592|
|128|0.0827|0.1638|0.2719|
|256|0|0|0|

On this specific dataset, **uniform selection outperformed** the diversity-greedy heuristic; do not report an invented improvement.

## Publishing and attribution

The raw CSV is excluded by default because submitting a dataset in chat does not authorize public redistribution. Add it to GitHub only after checking data-sharing rights and whether it should be publicly released before conference acceptance. `LICENSE` covers the code only. Confirm all author and contributor names before publishing. Avoid claiming a GitHub DOI or paper acceptance unless assigned.

Related independent manuscript: *Frequency-Dependent Spatial Similarity and Sparse Sensor Sampling of Linear-Array Photoacoustic Wavefields* (current working draft, not conference-ready and not yet validated with MATLAB).
