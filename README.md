# Early warnings of transitions in a minimal mathematical model

Web app: https://thomasmbury.github.io/hopf-early-warnings/

Companion to T. Bury and L. Glass, *Early warnings of disease from wearable devices: are nonlinear dynamic models relevant?*

The app simulates the model in Box 1 of the article,

$$\frac{dr}{dt} = r(c + br^2 - r^4), \qquad \frac{d\phi}{dt} = 2\pi,$$

with white noise added in Cartesian coordinates. It plots the variance over a rolling window, to see whether it rises before a transition.

Scenarios:

- `#fold`: fold of limit cycles (Fig. 3a)
- `#subcritical`: subcritical Hopf bifurcation (Fig. 3b)
- `#noise`: noise-induced transition (Fig. 3c)
- `#supercritical`: supercritical Hopf bifurcation
- `#steady`: steady state, no transition

Add the tag to the address to link to a scenario.

To run it offline, open `index.html` in a browser. `scripts/seed_scan.py` is a Python version of the simulation, used to pick the default runs.

Individual runs differ from those in Fig. 3 because the random numbers differ. In the noise-induced scenario, only runs that jump after 20 s are shown.

MIT license.
