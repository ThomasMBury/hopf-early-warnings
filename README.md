# Early warnings of transitions in a minimal mathematical model

An interactive web app to accompany T. Bury and L. Glass, *Early warnings of disease from wearable devices: are nonlinear dynamic models relevant?*

The app simulates the model in Box 1 of the article,

$$\frac{dr}{dt} = r(c + br^2 - r^4), \qquad \frac{d\phi}{dt} = 2\pi,$$

with Gaussian white noise of intensity $\sigma$ added to the equations for $dx/dt$ and $dy/dt$, where $x = r\cos\phi$ and $y = r\sin\phi$. Readers can let $c$ drift toward a supercritical or subcritical Hopf bifurcation, let it drift down through the fold bifurcation at which the large oscillation disappears, or hold it fixed in the bistable region. They can then see whether the variance, computed over a rolling window, gives an early warning of the transition. If the run starts on the oscillation ($c > 0$), the variance is that of the detrended amplitude $r$; otherwise it is that of $x$.

## Use

Open `index.html` in a browser. Everything runs in the browser, and the page uses no external libraries. Add `#fold`, `#subcritical` or `#noise` to the end of the address to open a scenario of Fig. 3 of the article, or `#supercritical` or `#steady` for two further ones.

## Relation to the article

The model, noise intensity ($\sigma = 0.15$), rolling window (12.5 s), lead time (5 s) and the definition of the transition are those of Fig. 3, as is the detrending of $r$ (bandwidth 5 s). The random number generator differs from the one used for the figure, so individual runs differ. Over 300 runs per scenario, the statistics agree with the article's code:

| | App | Article's code |
|---|---|---|
| Fold: median Kendall τ (runs that stop after the fold) | 0.82 | 0.80 |
| Subcritical Hopf: median onset of the jump | 39.4 s | 39.1 s |
| Subcritical Hopf: median Kendall τ | 0.71 | 0.72 |
| Supercritical Hopf: median Kendall τ | 0.74 | 0.75 |

In the noise-induced scenario most runs jump within the first 10 s, too soon to show a trend, so "New random fluctuations" redraws until the jump comes after 20 s.

`scripts/seed_scan.py` reproduces the app's simulation in Python. It was used to choose a typical run for each scenario.

## License

MIT. See `LICENSE`.
