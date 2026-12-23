"""Reproduce the simulation in index.html (mulberry32 + Box-Muller) for many
seeds at once, and pick typical runs for each preset (the seeds in PRESETS).

Usage: python scripts/seed_scan.py   (needs numpy and scipy)"""
import numpy as np
from scipy.stats import kendalltau

M = np.uint32(0xFFFFFFFF)
def mul(a, b):  # Math.imul on uint32 arrays
    return (a.astype(np.uint64) * b.astype(np.uint64) & 0xFFFFFFFF).astype(np.uint32)

def sim(seeds, b, c0, c1, T=50, sigma=0.15, W=12.5):
    a = seeds.astype(np.uint32)
    def u():
        nonlocal a
        a = (a.astype(np.uint64) + 0x6D2B79F5 & 0xFFFFFFFF).astype(np.uint32)
        t = a.copy()
        t = mul(t ^ (t >> np.uint32(15)), t | np.uint32(1))
        t = t ^ ((t.astype(np.uint64) + mul(t ^ (t >> np.uint32(7)), t | np.uint32(61)).astype(np.uint64)) & 0xFFFFFFFF).astype(np.uint32)
        return (t ^ (t >> np.uint32(14))).astype(np.float64) / 4294967296
    DT, DTO = 0.01, 0.1
    per, nB, nO = 10, round(W / DTO), round(T / DTO)
    n = nB + nO + 1
    S = len(seeds)
    X = np.zeros((n, S)); Y = np.zeros((n, S))
    x = np.zeros(S); y = np.zeros(S)
    sq = sigma * np.sqrt(DT); cw, sw = np.cos(2*np.pi*DT), np.sin(2*np.pi*DT)
    t0 = -nB * DTO
    for i in range(1, n):
        for k in range(per):
            tt = t0 + ((i - 1) * per + k) * DT
            c = c0 + (c1 - c0) * tt / T
            r2 = x*x + y*y
            g = c + b*r2 - r2*r2
            xr, yr = x + g*x*DT, y + g*y*DT
            u1 = u(); u2 = u()
            rad = np.sqrt(-2*np.log(u1)); th = 2*np.pi*u2
            x = xr*cw - yr*sw + sq*rad*np.cos(th)
            y = xr*sw + yr*cw + sq*rad*np.sin(th)
        X[i] = x; Y[i] = y
    t = t0 + np.arange(n) * DTO
    return t, X, Y, nB

def analyse(t, X, Y, i0, c0, c1, T=50, W=12.5, lead=5):
    m = 10; half = 4
    r = np.hypot(X, Y)
    out = []
    for s in range(X.shape[1]):
        rs = np.array([r[max(0,i-5):min(len(r),i+half+1), s].mean() for i in range(len(r))])
        hi = np.nonzero(rs[i0:] > 0.85)[0]
        tj = None
        if hi.size:
            j = i0 + hi[0]
            while j > 0 and rs[j] > 0.35: j -= 1
            tj = max(t[j], 0)
        th = T * (-c0) / (c1 - c0) if (c1 > c0 and c0 < 0 < c1) else None
        tt = tj if tj is not None and (th is None or tj <= th) else th
        win = round(W / 0.1)
        xs = X[:, s]
        V = np.full(len(xs), np.nan)
        for i in range(win-1, len(xs)):
            V[i] = xs[i-win+1:i+1].var(ddof=1)
        cut = T if tt is None else tt - lead
        idx = (t >= -1e-9) & (t <= cut + 1e-9)
        tau = kendalltau(t[idx], V[idx])[0] if idx.sum() >= 3 else np.nan
        out.append((tj, tau))
    return out

seeds = np.arange(1, 301)
for name, (b, c0, c1) in {"steady": (2, -2, -2), "super": (-1, -2, 0.25),
                          "sub": (2, -2, 0.25), "noise": (2, -0.5, -0.5)}.items():
    t, X, Y, i0 = sim(seeds, b, c0, c1)
    res = analyse(t, X, Y, i0, c0, c1)
    tj = np.array([np.nan if a is None else a for a, _ in res]); tau = np.array([b_ for _, b_ in res])
    print(f"== {name}: jumps {np.isfinite(tj).mean():.2f}, median onset {np.nanmedian(tj) if np.isfinite(tj).any() else float('nan'):.1f}, median tau {np.nanmedian(tau):.2f}")
    if name == "noise":
        ok = np.isfinite(tj) & (tj > 30) & (tj < 45)
        cand = seeds[ok]; print("  jump 30-45 s:", list(zip(cand[:15], np.round(tj[ok][:15],1), np.round(tau[ok][:15],2))))
    else:
        med_tau = np.nanmedian(tau)
        score = np.abs(tau - med_tau) + (np.abs(tj - np.nanmedian(tj)) / 10 if name == "sub" else 0)
        best = np.argsort(np.nan_to_num(score, nan=9))[:5]
        print("  typical:", [(seeds[i], None if np.isnan(tj[i]) else round(tj[i],1), round(tau[i],2)) for i in best])
