import csv

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def row_width(y, alpha):
    peak = int(alpha.argmax())
    if alpha[peak] < 0.5:
        return 0.0
    a = b = peak
    while a > 0 and alpha[a - 1] >= 0.5:
        a -= 1
    while b < len(y) - 1 and alpha[b + 1] >= 0.5:
        b += 1
    left, right = y[a], y[b]
    if a > 0:
        left += (alpha[a] - 0.5) / (alpha[a] - alpha[a - 1]) * (y[a - 1] - y[a])
    if b < len(y) - 1:
        right += (alpha[b] - 0.5) / (alpha[b] - alpha[b + 1]) * (y[b + 1] - y[b])
    return right - left


def surface_width(y, z, lower, upper):
    w1, w2 = row_width(y, lower), row_width(y, upper)
    return w1 + (w1 - w2) * z[0] / (z[1] - z[0]) if w2 > 0 else w1


def depth(z, T, solidus):
    molten = int(np.cumprod(T >= solidus).sum())
    if molten == 0:
        return 0.0
    if molten == len(T):
        return z[-1]
    a, b = molten - 1, molten
    return z[a] + (T[a] - solidus) / (T[a] - T[b]) * (z[b] - z[a])


def peak_temperature(case, until):
    peak = peak_temperature(case.parent, until) if case.parent else np.zeros(case.shape)
    for t in case.times():
        if float(t) <= until + 1e-6:
            peak = np.maximum(peak, np.where(case.read("alpha.metal", t) > 0.5, case.read("T", t), 0))
    return peak


def measure(case, time):
    alpha = case.read("alpha.metal", case.find_time(time))
    peak = peak_temperature(case, time)
    above = case.z > 0
    z_up, z_down = case.z[above], -case.z[~above][::-1]
    columns = (alpha * case.dz)[:, :, above].sum(2)
    bead = alpha[:, :, above]
    below = peak[:, :, ~above][:, :, ::-1]
    return dict(
        x_mm=case.x,
        height_mm=columns.max(1),
        width_mm=np.array([surface_width(case.y, z_up, b[:, 0], b[:, 1]) for b in bead]),
        area_mm2=(columns * case.dy).sum(1),
        fused_depth_mm=np.array([max(depth(z_down, T, case.plate_solidus) for T in plane) for plane in below]),
    )


def plot(cases, time, out):
    shapes = [measure(c, time) for c in cases]
    stem = f"{'_vs_'.join(c.name for c in cases)}_bead_{time:g}s"
    for case, shape in zip(cases, shapes):
        with open(out / f"{case.name}_bead_{time:g}s.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(shape)
            writer.writerows([f"{v:.4f}" for v in row] for row in zip(*shape.values()))
    titles = dict(height_mm="height (mm)", width_mm="width at plate surface (mm)", area_mm2="area above plate (mm$^2$)",
                  fused_depth_mm="fused depth (mm)")
    fig, axes = plt.subplots(2, 2, figsize=(9, 5.6), sharex=True, layout="constrained")
    for ax, (key, title) in zip(axes.flat, titles.items()):
        for case, shape in zip(cases, shapes):
            ax.plot(shape["x_mm"], shape[key], marker=".", ms=4, lw=1.3, label=f"{case.name}: {case.label}")
        ax.set_ylabel(title)
        ax.grid(alpha=0.3)
    bead = np.any([s["height_mm"] > 0.05 for s in shapes], axis=0)
    axes[0, 0].set_xlim(shapes[0]["x_mm"][bead].min() - 1, shapes[0]["x_mm"][bead].max() + 1)
    axes[0, 0].legend(fontsize=7)
    for ax in axes[1]:
        ax.set_xlabel("x (mm)")
    fig.suptitle(f"Bead shape at t = {time:g} s", fontsize=11)
    path = out / f"{stem}.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    return path
