# Robust control in MATLAB

A continuous-time SISO example with uncertain numerator coefficients. The nominal plant is
`G(s) = (6s + 10) / ((s + 5)(s^2 + 4s + 30))`.

Run `verify_model` in MATLAB with Control System Toolbox and Robust Control Toolbox. The GitHub Actions workflow uses MATLAB R2024b.

The simulation compares the peak gain against the stationary point of the squared frequency response, constructs the weighted plant, and checks a mixed-sensitivity controller with an LMI solver. It tests stability, tracking and disturbance rejection across a grid of coefficient pairs. The time-domain checks use a 5% settling band.

The workflow saves six plots, two CSV tables, a MAT file and a JSON summary in the `matlab-results` artifact. A successful test requires numerical synthesis. Analytical fallback alone cannot pass the test. The status of each design requirement is recorded separately in `models.csv`.
