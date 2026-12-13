# Measuring g with a simple pendulum

Independent project: determination of the gravitational acceleration *g* from pendulum
measurements, with a least-squares fit, uncertainty propagation and a systematic-error budget.
The methods follow those used in undergraduate laboratory coursework (SDU), but the
measurements here were taken separately, on my own, for this project.

## Method
- Pendulum: thread + small mass, amplitude ≈ 8–10°.
- 7 lengths *L* (0.20–1.00 m), measured from the pivot to the centre of mass of the bob (ruler, ±1 mm).
- For each length, the time of 10 oscillations was measured 5 times with a phone stopwatch.
- Model: T² = (4π²/g)·L. Weighted fit with `scipy.optimize.curve_fit` (`absolute_sigma=True`).
  Random errors: standard error of the mean of the timings, plus the ruler uncertainty propagated
  into T² (effective-variance method).
- Finite-amplitude correction: T = T₀(1 + θ₀²/16), θ₀ = 9° (range 8–10° used as uncertainty).
- Systematic errors estimated by re-fitting with each effect shifted: amplitude, position of the
  centre of mass (±2 mm, assumed), constant stopwatch start/stop delay (0.1 s, assumed).

## Result
![fit](results/fit.png)

```
g = 9.77 ± 0.02 (stat) ± 0.13 (syst) m/s²
```
Raw fit without corrections: g = 9.74 ± 0.02 m/s². Reference value 9.81 m/s² lies within
0.3σ of the final result (total uncertainty).

## Discussion
- The raw statistical result (9.74 ± 0.02) differs from 9.81 by about 4σ, so the statistical error
  alone does not describe the accuracy. The finite-amplitude correction (≈ +0.4% in g) removes
  about half of the gap.
- The systematic budget is dominated by the assumed stopwatch delay (0.13 m/s²); this value is an
  assumption, not a measurement, and is conservative because start and stop delays partly cancel.
  Using a phone video (frame-by-frame) or a photogate would reduce it.
- One timing at L = 0.5 m (14.52 s) is an outlier; it was kept in the data. Removing it changes g by
  less than 0.005 m/s².
- χ²/ν ≈ 0.25 < 1 indicates that the random errors were slightly overestimated (only 5 repeats per length).
- Improvements: smaller amplitude, longer timing series (20–30 oscillations), more repeats, direct
  measurement of the bob's centre of mass, an Arduino + photogate for automatic timing.

## Run
```
pip install -r requirements.txt
python analysis.py
```
Outputs `results/fit.png` and `results/results.txt`.
