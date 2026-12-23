# Early warnings of a sudden transition to oscillation

An interactive web app to accompany T. Bury and L. Glass, *Early warnings of disease from wearable devices: are nonlinear dynamic models relevant?*

The app simulates the model in Box 1 of the article,

$$\frac{dr}{dt} = r(c + br^2 - r^4), \qquad \frac{d\phi}{dt} = 2\pi,$$

with Gaussian white noise of intensity $\sigma$ added to the equations for $dx/dt$ and $dy/dt$, where $x = r\cos\phi$ and $y = r\sin\phi$. Readers can let $c$ drift towards a supercritical or subcritical Hopf bifurcation, or hold it fixed in the bistable region. They can then see whether the variance of $x$, computed over a rolling window, gives an early warning of the transition.

## Use

Open `index.html` in a browser. Everything runs in the browser, and the page uses no external libraries. Add `#steady`, `#supercritical`, `#subcritical` or `#noise` to the end of the address to open a scenario of Fig. 3 of the article.

## Relation to the article

The model, noise intensity ($\sigma = 0.15$), rolling window (12.5 s), lead time (5 s) and the definition of the transition are those of Fig. 3. The random number generator differs from the one used for the figure, so individual runs differ. Over 300 runs per scenario, the statistics agree with the figure:

| | App | Fig. 3 |
|---|---|---|
| Subcritical Hopf: median onset of the jump | 39.4 s | 39.1 s |
| Subcritical Hopf: median Kendall τ | 0.71 | 0.72 |
| Supercritical Hopf: median Kendall τ | 0.74 | 0.75 |

`scripts/seed_scan.py` reproduces the app's simulation in Python. It was used to choose a typical run for each scenario.

## License

MIT. See `LICENSE`.
