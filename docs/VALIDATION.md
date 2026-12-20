# Numerical verification — 4.2.0

Run `python -m unittest discover -s tests -v` from the repository root. Tests operate offline. Four optional station subtests skip absent records. A local Linux/Python 3.11 run with all four installed passed eight test methods. The Windows/Linux workflow is configured, not a claim that hosted runs have passed.

## Independent linear integration check

`tests/test_dynamics.py` compares all ten floor displacement histories with SciPy `lsim` (continuous state-space propagation with piecewise linear input). The reference assembles a tridiagonal stiffness independently but shares the mass, parameters and damping matrix. Input: 0.001 sin(7t) g, t=0…2 s, samples every 5 ms, initially at rest. Error = maximum absolute difference at input times divided by maximum absolute reference displacement over all floors and times.

| Case | 5 ms | 2.5 ms |
|---|---:|---:|
| A | 0.04562% | 0.01141% |
| B | 0.02885% | 0.00722% |
| C | 0.07388% | 0.01847% |

Each refined error must be below 0.1% and below 40% of its coarse value. Frequencies are checked separately against the eigenvalues of the assembled mass-normalized operator.

## Other checks

- Zero excitation produces zero displacement and no yielding from rest.
- Decoupled undamped oscillators at 5 rad/s: compare the forced interval with `(cos(5t)−1)/25` m for 1 m/s² base acceleration. After a linear release, check constancy of the discrete midpoint energy. This is not an energy audit of nonlinear multi-story cases.
- A stronger sinusoid exercises yielding and positive slider work in C. Residual and time-step comparisons check internal consistency, not independent nonlinear validation.
- Additional tests cover input rejection, deterministic PGA, optional station data and offline export including PNG integrity and story count.

## Reproducibility and limits

See [demo checks](checks.txt) and [input samples](../examples/synthetic_motion.csv). Review any change in yield flags or drift envelope discrepancy above 1%. File completion is not a scientific acceptance test. No independent OpenSees comparison or experimental calibration is claimed. The Loma Prieta mirror has not been checked sample by sample against PEER. See [data terms](../DATA_SOURCES.md).
