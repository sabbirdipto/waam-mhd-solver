import io

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from PIL import Image

SPEED_MAX = 0.3
T_RANGE = 300, 2200


def load(case, time):
    alpha, T, U = (case.read(f, time) for f in ("alpha.metal", "T", "U"))
    return dict(case=case, time=float(time), metal=alpha > 0.5, alpha=alpha, T=T, U=U)


def surface(data):
    metal = data["metal"]
    top = metal.shape[2] - 1 - np.argmax(metal[:, :, ::-1], axis=2)
    i, j = np.indices(top.shape)
    return data["T"][i, j, top], data["U"][i, j, top]


def mark_pool(ax, x, y, T, case):
    ax.contour(x, y, T.T, [case.solidus], colors="0.45", linewidths=0.8)
    ax.contour(x, y, T.T, [case.liquidus], colors="k", linewidths=1.1)


def draw_top(ax, data, x_range):
    case = data["case"]
    T, U = surface(data)
    speed = np.hypot(U[..., 0], U[..., 1])
    image = ax.pcolormesh(case.x, case.y, speed.T, cmap="viridis", vmin=0, vmax=SPEED_MAX, shading="nearest")
    mark_pool(ax, case.x, case.y, T, case)
    i = np.flatnonzero((case.x > x_range[0]) & (case.x < x_range[1]))[::2]
    j = np.flatnonzero(np.abs(case.y) < 6)[::2]
    u, v = U[np.ix_(i, j)][..., 0], U[np.ix_(i, j)][..., 1]
    hot = (T[np.ix_(i, j)] > case.liquidus) & (np.hypot(u, v) > 0.01)
    X, Y = np.meshgrid(case.x[i], case.y[j], indexing="ij")
    ax.quiver(X[hot], Y[hot], u[hot], v[hot], color="w", scale=4, width=0.0025)
    arc = case.arc_x(data["time"])
    if arc is not None:
        ax.plot(arc, 0, "r+", ms=9, mew=1.6)
    ax.set(xlim=x_range, ylim=(-6, 6), aspect="equal", ylabel="y (mm)")
    return image


def draw_side(ax, data, x_range):
    case = data["case"]
    j = np.argmin(np.abs(case.y))
    T = np.where(data["metal"][:, j], data["T"][:, j], np.nan)
    image = ax.pcolormesh(case.x, case.z, T.T, cmap="inferno", vmin=T_RANGE[0], vmax=T_RANGE[1], shading="nearest")
    mark_pool(ax, case.x, case.z, T, case)
    ax.axhline(0, color="w", lw=0.6, ls=":")
    ax.yaxis.set_major_locator(MultipleLocator(2))
    ax.set(xlim=x_range, ylim=(max(case.z[0], -6), 5), aspect="equal", xlabel="x (mm)", ylabel="z (mm)")
    return image


def figure(datasets, x_range):
    n = len(datasets)
    heights = [12, 5 - max(datasets[0]["case"].z[0], -6)]
    height = 4.8 * sum(heights) / (x_range[1] - x_range[0]) + 1.5
    fig, axes = plt.subplots(2, n, figsize=(5.6 * n + 0.8, height), squeeze=False, sharex="col",
                             height_ratios=heights, layout="constrained")
    for k, data in enumerate(datasets):
        top = draw_top(axes[0, k], data, x_range)
        side = draw_side(axes[1, k], data, x_range)
        axes[0, k].set_title(f"{data['case'].name}: {data['case'].label}", fontsize=10)
    fig.colorbar(top, ax=axes[0], label="surface speed (m/s)", extend="max")
    fig.colorbar(side, ax=axes[1], label="temperature (K)", extend="max")
    fig.suptitle(f"t = {datasets[0]['time']:.1f} s", fontsize=11)
    return fig


def track_window(case, time, behind=16, ahead=7):
    source = case if case.arc_x(time) is not None else case.parent
    arc = source.arc_x(min(float(time), float(source.times()[-1])))
    return arc - behind, arc + ahead


def plot(cases, time, out):
    data = [load(c, c.find_time(time)) for c in cases]
    fig = figure(data, track_window(cases[0], time))
    path = out / f"{'_vs_'.join(c.name for c in cases)}_melt_pool_{time:g}s.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    return path


def color_palette():
    maps = [matplotlib.colormaps["viridis"](np.linspace(0, 1, 100)), matplotlib.colormaps["inferno"](np.linspace(0, 1, 120))]
    grey = np.repeat(np.linspace(0, 1, 35)[:, None], 4, axis=1)
    colors = np.concatenate(maps + [grey, [[1, 0, 0, 1]]])[:, :3]
    image = Image.new("P", (1, 1))
    image.putpalette((255 * colors).round().astype(np.uint8).tobytes())
    return image


def animate(cases, out, x_range=None, dpi=90, frame_ms=250):
    times = [t for t in cases[0].times() if all(any(abs(float(t) - float(s)) < 1e-6 for s in c.times()) for c in cases)]
    if x_range is None:
        x_range = track_window(cases[0], times[0])[0] + 8, track_window(cases[0], times[-1])[1]
    frames = []
    for t in times:
        fig = figure([load(c, c.find_time(float(t))) for c in cases], x_range)
        buffer = io.BytesIO()
        fig.savefig(buffer, dpi=dpi)
        plt.close(fig)
        frames.append(Image.open(buffer).convert("RGB"))
    palette = color_palette()
    frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    path = out / f"{'_vs_'.join(c.name for c in cases)}.gif"
    frames[0].save(path, save_all=True, append_images=frames[1:], duration=[frame_ms] * (len(frames) - 1) + [1500], loop=0, optimize=True)
    return path
