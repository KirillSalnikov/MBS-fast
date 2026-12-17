"""Vector plates from elementary formulas and the lab data. Run from book root."""

import matplotlib
import numpy as np
from scipy.special import roots_legendre, sph_harm_y

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Arc, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "mathtext.fontset": "dejavusans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.65,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
    }
)
N = "#102C45"
B = "#245BB2"
T = "#007D77"
A = "#C35124"
G = "#637990"
W = "#D7E5F0"
L = "#EFF6F9"
plt.rcParams.update(
    {
        "text.color": N,
        "axes.labelcolor": N,
        "axes.edgecolor": G,
        "xtick.color": N,
        "ytick.color": N,
        "lines.linewidth": 1.65,
    }
)
x, t, u = (
    np.loadtxt("data/mueller.csv", delimiter=",", skiprows=1).T[0],
    np.loadtxt("data/mueller.csv", delimiter=",", skiprows=1)[:, 1:],
    np.loadtxt("data/direct.csv", delimiter=",", skiprows=1)[:, 1:],
)
se = np.loadtxt("data/sem.csv", delimiter=",", skiprows=1)
d = np.genfromtxt("data/orders.csv", delimiter=",", names=True)


def write(name):
    plt.savefig(
        "figures/" + name + ".pdf",
        bbox_inches="tight",
        pad_inches=0.05,
        transparent=True,
    )
    plt.close()


def new(h=2):
    _fig, ax = plt.subplots(figsize=(6, h))
    ax.axis("off")
    ax.set(xlim=(0, 12), ylim=(0, 2 * h), aspect="equal")
    return ax


def grid(ax):
    ax.grid(color=W, linewidth=0.55)
    ax.set_axisbelow(True)


def arr(ax, p, q, c=N, w=1.35, style="-|>"):
    ax.add_patch(
        FancyArrowPatch(
            p,
            q,
            arrowstyle=style,
            color=c,
            lw=w,
            mutation_scale=10,
            shrinkA=0,
            shrinkB=0,
        )
    )


def lab(ax, x, y, s, c=N, **kw):
    ax.text(x, y, s, color=c, ha="center", va="center", **kw)


def seg(ax, p, q, c=G, **kw):
    ax.plot(*np.array([p, q]).T, color=c, lw=kw.pop("lw", 1), **kw)


def poly(ax, pts, fc=L, ec=N, lw=1):
    ax.add_patch(Polygon(pts, facecolor=fc, edgecolor=ec, lw=lw))


def hexagon(x, y, r):
    a = np.arange(6) * np.pi / 3
    return np.column_stack([x + r * np.cos(a), y + r * np.sin(a)])


def prism(ax, x, y, r, h, cover=False):
    base = hexagon(x, y, r) * [1, 0.49] + [0, 0.51 * y]
    top = base + [0, h]
    for j, c in zip(
        [3, 4, 5],
        (
            ["#176078", "#167D85", "#135573"]
            if cover
            else ["#A2D6D8", "#CFECEB", "#80BECA"]
        ),
    ):
        poly(
            ax,
            [base[j], base[(j + 1) % 6], top[(j + 1) % 6], top[j]],
            c,
            ("#99E8DF" if cover else T),
        )
    poly(ax, top, ("#278F93" if cover else "#E4F6F4"), ("#99E8DF" if cover else T))
    for j in [0, 1, 2]:
        seg(ax, base[j], base[j + 1], ("#81C8CD" if cover else T), ls=":", lw=0.8)


ax = new(4.0)
a = np.linspace(-np.pi, np.pi, 721)
for r in np.arange(1, 5.8, 0.52):
    ax.plot(6 + r * np.cos(a), 4 + 0.69 * r * np.sin(a), lw=0.53, color="#276079")
for g in np.linspace(0, 2 * np.pi, 36, endpoint=False):
    seg(ax, (6, 4), (6 + 5.68 * np.cos(g), 4 + 3.92 * np.sin(g)), "#265972", lw=0.48)
r = 2.35 + np.interp(abs(a) * 180 / np.pi, x, np.log10(t[:, 0] / min(t[:, 0]))) * 1.13
for i in range(6):
    ax.plot(
        6 + (r - 0.12 * i) * np.cos(a),
        4 + 0.69 * (r - 0.12 * i) * np.sin(a),
        lw=1.7 if not i else 0.6,
        color=["#FFBB62", "#F9A051", "#C97F54", "#A06658", "#835A56", "#5C4E54"][i],
    )
prism(ax, 6, 2.88, 1.56, 2.28, True)
for i in range(-2, 3):
    arr(ax, (0.32, 4 + i * 0.37), (4.1, 4 + i * 0.37), "#9BE7EA", 0.95)
write("cover")
ax = new(1.34)
for j, (head, bottom) in enumerate(
    [
        ("Пучки", "геометрия"),
        ("Поле $J$", "амплитуды"),
        ("Матрица $T$", "моды"),
        ("Среднее $G$", "произведения"),
        ("Матрица $M$", "наблюдение"),
    ]
):
    k = 0.04 + 2.42 * j
    ax.add_patch(
        FancyBboxPatch(
            (k, 0.4),
            2.06,
            1.72,
            boxstyle="round,pad=0.035,rounding_size=0.11",
            fc=[L, "#DDF4F0", N, "#FFF1E7", L][j],
            ec="none",
        )
    )
    lab(ax, k + 1.03, 1.57, head, "white" if j == 2 else N, fontsize=8.7, weight="bold")
    lab(ax, k + 1.03, 0.96, bottom, "#A9ECE6" if j == 2 else G, fontsize=7.6)
    if j < 4:
        arr(ax, (k + 2.08, 1.28), (k + 2.37, 1.28), T, 1.1)
write("flow")
ax = new(2.07)
prism(ax, 2.8, 0.91, 1.63, 2.35)
arr(ax, (0.75, 0.91), (0.75, 3.26), N, 1, "<->")
lab(ax, 0.41, 2.1, "$H$")
v = hexagon(8.7, 2.04, 2.08)
poly(ax, v, "#E7F5F5", T)
arr(ax, v[3], v[0], B, 1.1, "<->")
lab(ax, 7.63, 2.35, "$D$", B)
arr(ax, (9.1, 3.84), (9.1, 0.24), A, 1.1, "<->")
lab(ax, 9.47, 2.8, "$F$", A)
seg(ax, (8.7, 2.04), v[2], T, ls="--")
lab(ax, 7.7, 3.04, "$D/2$", T)
write("prism")
ax = new(1.95)
for y in [1.32, 1.97, 2.62]:
    arr(ax, (0.15, y), (3.25, y), B)
for a in [0.55, 1.22, 1.89, 2.56]:
    seg(ax, (a, 0.85), (a, 3.09), B, lw=0.6)
prism(ax, 4.35, 1.3, 1, 1.35)
lab(ax, 1.9, 3.5, "падающая волна", B)
arr(ax, (5.5, 1.97), (11.6, 1.97), G)
lab(ax, 10.8, 1.56, "вперёд")
arr(ax, (5.5, 1.97), (9.25, 3.63), A, 1.8)
lab(ax, 9.93, 3.55, r"$\hat{\mathbf{s}}$", A)
ax.add_patch(Arc((5.5, 1.97), 4.4, 4.4, theta1=0, theta2=23.9, color=T, lw=1.2))
lab(ax, 8.15, 2.46, "$\\Theta$", T)
arr(ax, (3.36, 0.52), (0.54, 0.52), G)
lab(ax, 4.25, 0.52, "назад")
write("directions")
ax = new(2.04)
poly(ax, [(2, 0.4), (8, 0.4), (8, 3.7), (2, 3.7)], "#E6F3F4", T)
for y in [0.0, 0.26, 0.52]:
    a1 = (2, 2.65 + y)
    a2 = (8, 1.07 + y)
    a3 = (5.45, 0.4 + y)
    arr(ax, (0.24, 3.39 + y), a1, B, 1.05)
    arr(ax, a1, (0.24, 1.91 + y), A, 1.05)
    arr(ax, a1, a2, B, 1.05)
    arr(ax, a2, (10.6, 0.0 + y), B, 1.05)
    arr(ax, a2, (5.46 - 3.8 * y, 0.4), A, 1.05)
lab(ax, 5.05, 3.26, "внутри кристалла", T)
lab(ax, 1, 1.57, "отражение", A, fontsize=8)
lab(ax, 9.97, 1.57, "выходящий пучок", B)
seg(ax, (8, 1.07), (8, 1.59), A, lw=3)
arr(ax, (10.1, 3.25), (8.12, 1.64), T, 1)
lab(ax, 10.53, 3.56, "апертура", T)
lab(ax, 3.9, 0.84, "следующая грань", A, fontsize=8)
write("beams")


def chart(h=2.3):
    _f, ax = plt.subplots(figsize=(5.65, h))
    grid(ax)
    return ax


def theta(ax):
    ax.set_xticks(np.arange(0, 181, 30))
    ax.set_xlim(0, 180)
    ax.set_xlabel("Угол рассеяния Θ, градусы")


a = np.linspace(-0.32, 0.32, 801)
ax = chart(1.86)
for n, c in [(6, T), (16, B)]:
    ax.plot(a, np.sinc(n * a) ** 2, c=c, label=rf"$D/\lambda={n}$")
ax.set(
    xlabel=r"Разность направляющих косинусов $q_x$",
    ylabel="Доля интенсивности",
    ylim=(-0.02, 1.04),
)
ax.legend(frameon=False)
write("sinc")
ax = chart(1.7)
p = np.linspace(0, 2 * np.pi, 320)
ax.plot(p, 2 + 2 * np.cos(p), color=B, label="Когерентная сумма")
ax.axhline(2, color=A, ls="--", label="Сумма интенсивностей")
ax.set(
    xticks=np.pi * np.arange(5) / 2,
    xticklabels=["0", "π/2", "π", "3π/2", "2π"],
    xlabel="Разность фаз",
    ylabel="Интенсивность",
    xlim=(0, 2 * np.pi),
)
ax.legend(loc="lower left", framealpha=0.95, fontsize=7.6)
write("phase")
fig, axs = plt.subplots(1, 3, figsize=(6, 1.72), layout="constrained")
cm = LinearSegmentedColormap.from_list("yc", [B, "#F7F9FA", A])
for ax, (l, m) in zip(axs, [(1, 0), (3, 1), (4, 3)]):
    z = sph_harm_y(
        l,
        m,
        np.linspace(0, np.pi, 192)[:, None],
        np.linspace(0, 2 * np.pi, 384)[None, :],
    ).real
    ax.imshow(
        z, cmap=cm, extent=[0, 360, 180, 0], vmin=-abs(z).max(), vmax=abs(z).max()
    )
    ax.set(
        xticks=[0, 180, 360],
        yticks=[0, 90, 180],
        xlabel="φ, °",
        title=rf"$\ell={l},\ m={m}$",
    )
    if m == 0:
        ax.set_ylabel("θ, °")
write("harmonics")
fig, axs = plt.subplots(1, 2, figsize=(5.8, 2.1), layout="constrained")
for j, ax in enumerate(axs):
    mu, w = roots_legendre(12)
    xx, yy = np.meshgrid(np.arange(36) * 10 + 5, mu)
    ax.scatter(xx, yy, s=6, color=W)
    sel = (xx < 30) & (yy < 0) if j == 1 else np.ones_like(xx, dtype=bool)
    ax.scatter(xx[sel], yy[sel], s=7, color=T if j else B)
    ax.set(
        xticks=[0, 90, 180, 270, 360],
        yticks=[-1, 0, 1],
        xlim=(-4, 364),
        ylim=(-1.1, 1.1),
        xlabel="Азимут φ, °",
        title=["Полная сфера  ·  432", "Сектор призмы  ·  18"][j],
    )
    if not j:
        ax.set_ylabel("cos β")
    if j:
        ax.add_patch(Rectangle((0, -1), 30, 1, ec=A, fc="none", lw=1))
write("nodes")
fig, axs = plt.subplots(1, 2, figsize=(5.8, 2.38), layout="constrained")
modes = np.array(
    [(l, m, p) for l in range(1, 7) for m in range(-l, l + 1) for p in (0, 1)]
)
s = 2 * (modes[:, 1] % 6) + (modes.sum(axis=1) % 2)
for j, ax in enumerate(axs):
    r = np.sort(s) if j else s
    mask = (r[:, None] == r[None, :]) * (1 + (r[:, None] >= 8))
    ax.imshow(mask, interpolation="nearest", cmap=ListedColormap([L, T, A]))
    ax.set(
        xticks=[0, 47, 95],
        yticks=[0, 47, 95],
        xlabel="Столбец",
        title=["По степени ℓ", "По сектору и чётности"][j],
    )
    if not j:
        ax.set_ylabel("Строка")
write("blocks")
ax = new(1.94)
for y, (s0, sgn) in enumerate(
    [(r"$m_o=2,\ m_i=2$", 0), (r"$m_o=1,\ m_i=-5$", 6), (r"$m_o=7,\ m_i=1$", 6)]
):
    k = 0.6 + 1.23 * y
    lab(ax, 1.58, k, s0, B)
    arr(ax, (3.02, k), (4.05, k), G)
    lab(ax, 5.04, k, r"$q=" + str(sgn) + "$", T)
    arr(ax, (5.87, k), (7.22, 2.47 if y else 0.6), T)
lab(ax, 8.28, 2.47, r"$|a+b|^2$", N, fontsize=11)
lab(ax, 8.28, 0.6, r"$|c|^2$", N, fontsize=11)
for v in (0.6, 2.47):
    arr(ax, (9.35, v), (10.69, 1.54), G)
lab(ax, 11.3, 1.54, "Σ", A, fontsize=17)
write("q")
ax = chart(2.2)
theta(ax)
ax.semilogy(x, t[:, 0], color=B, label="Т-матрица")
ax.semilogy(
    x[::6],
    u[::6, 0],
    ls="none",
    marker="o",
    ms=3,
    mfc="white",
    mec=A,
    label="Прямое среднее",
)
ax.set_ylabel("M₁₁, мкм²/ср")
ax.legend(frameon=False)
write("m11")
ax = chart(2.14)
theta(ax)
er = 100 * (t[:, 0] - u[:, 0]) / u[:, 0]
sigma = 100 * se[:, 0] / u[:, 0]
ax.fill_between(
    x, -sigma, sigma, color="#A6DCD6", label="±1 стандартная ошибка среднего"
)
ax.plot(x, er, c=B, lw=1.35, label="Отклонение от прямого среднего")
ax.scatter([104], [er[104]], color=A, s=15, zorder=3)
ax.annotate(
    "104°",
    (104, er[104]),
    (118, -0.82),
    color=A,
    arrowprops={"arrowstyle": "-", "color": A},
)
ax.axhline(0, color=G, lw=0.6)
ax.set(ylabel="Отклонение M₁₁, %", ylim=(-1.05, 0.81))
ax.legend(loc="upper left", fontsize=7.5, frameon=False)
write("err")
fig, axs = plt.subplots(2, 2, figsize=(6, 3.45), layout="constrained")
for ax, idx in zip(axs.ravel(), [(1, 2), (3,), (4, 7), (5, 6)]):
    grid(ax)
    for k, i in enumerate(idx):
        ax.plot(
            x,
            t[:, i] / t[:, 0],
            c=[B, A][k],
            ls=["-", "--"][k],
            lw=1.4,
            label=r"$M_{"
            + ["", "12", "21", "22", "33", "34", "43", "44"][i]
            + r"}/M_{11}$",
        )
    ax.set(xticks=[0, 60, 120, 180], xlim=(0, 180))
    ax.legend(
        ncol=2,
        fontsize=7.3,
        handlelength=1.3,
        loc="best",
        framealpha=0.86,
        columnspacing=0.7,
        borderaxespad=0.15,
    )
for ax in axs[-1]:
    ax.set_xlabel("Θ, градусы")
write("others")
for name, q1, dim, mark in [
    ("in", d[d["Lout"] == 20], "Lin", "in"),
    ("out", np.sort(d[d["Lin"] == 160], order="Lout"), "Lout", "out"),
]:
    ax = chart(2.12)
    for field, c, style, ttl in [
        ("M11_max_pct", B, "o-", "Максимум M₁₁"),
        ("back_pct", A, "s--", "M₁₁ назад"),
        ("M11_integral_pct", T, "^:", "Интегральная"),
    ]:
        ax.semilogy(q1[dim], q1[field], style, c=c, label=ttl, ms=4)
    ax.axhline(1, lw=0.9, c=G, ls="--")
    ax.set(xticks=q1[dim], xlabel=r"$L_{\rm " + mark + "}$", ylabel="Расхождение, %")
    ax.legend(
        frameon=False,
        fontsize=7.6,
        ncol=3,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.98),
    )
    write(name)
ax = chart(2.12)
k = np.geomspace(30, 800)
for c, b, l in [(B, 1, "Полная"), (T, 1 / 18, "Блоки, оценка")]:
    a = np.ceil(2.04 * k)
    f = np.ceil(1.525 * k)
    ax.loglog(k, 32 * b * a * (a + 2) * f * (f + 2) / 2**30, c=c, label=l)
for gb, hh in [(24, 16), (64, 78)]:
    ax.axhline(gb, ls="--", lw=0.8, c=G)
    ax.text(31, hh, str(gb) + " ГиБ", size=7)
ax.set(
    xticks=[40, 80, 200, 400, 760],
    xticklabels=["40", "80", "200", "400", "760"],
    ylabel="Объём, ГиБ",
    xlabel="$ka$",
    xlim=(30, 800),
)
ax.tick_params(which="minor", labelbottom=False)
ax.legend(frameon=False, loc="lower right")
write("memory")
ax = new(1.98)
for i, (y, s, n) in enumerate(
    [(3.26, "Кольца", 16), (2.03, "Секторы", 8), (0.8, "Блоки узлов", 6)]
):
    lab(ax, 1.19, y, s, weight="bold", fontsize=8.5)
    for j in range(n):
        xx = 2.65 + j * 9.15 / n
        ax.add_patch(
            Rectangle(
                (xx, y - 0.35),
                9.15 / n - 0.065,
                0.7,
                ec="none",
                fc=[B, T, A][i],
                alpha=0.85 if (i + j) % 2 == 0 else 0.58,
            )
        )
        if i:
            lab(
                ax,
                xx + 4.575 / n - 0.032,
                y,
                str(j + 1),
                "white",
                weight="bold",
                fontsize=8,
            )
    if i < 2:
        for xx in [3.7, 7.22, 10.8]:
            arr(ax, (xx, y - 0.41), (xx, y - 0.82), G, 0.9)
write("stream")
# Geometry of a detector orbit at fixed scattering angle. Oblique parallel view.
ax = new(1.86)
t0 = np.linspace(0, 2 * np.pi, 361)
cx, cy = 7.85, 1.82
r1, r2 = 0.65, 1.44
origin = np.array([3.56, cy])
arr(ax, (0.32, cy), origin, B, 1.5)
lab(ax, 1.65, 2.24, "падающий луч", B)
seg(ax, origin, (cx, cy + r2), G, lw=0.8, ls="--")
seg(ax, origin, (cx, cy - r2), G, lw=0.8, ls="--")
arr(ax, origin, (10.65, cy), N, 1)
lab(ax, 11.02, cy, r"$\hat{\mathbf{d}}$")
ax.plot(cx + r1 * np.cos(t0), cy + r2 * np.sin(t0), color=T, lw=1.5)
det = [cx + r1 * np.cos(1.18), cy + r2 * np.sin(1.18)]
arr(ax, origin, det, A, 1.5)
lab(ax, 6.11, 3.04, r"$\hat{\mathbf{s}}$", A, fontsize=11)
ax.add_patch(Arc(origin, 3.2, 3.2, theta1=0, theta2=16.48, color=A, lw=1.1))
lab(ax, 5.55, 2.1, r"$\Theta$", A)
arr(
    ax,
    (cx + r1 * np.cos(-0.92), cy + r2 * np.sin(-0.92)),
    (cx + r1 * np.cos(-0.55), cy + r2 * np.sin(-0.55)),
    T,
    1.7,
)
lab(ax, 8.9, 0.86, r"$\alpha$", T, fontsize=12)
ax.scatter(*origin, s=21, c=N, zorder=6)
lab(ax, 3.55, 1.35, "кристалл")
lab(ax, 10.03, 3.15, "детектор", A)
seg(ax, (9.12, 3.12), det, A, lw=0.7)
ax.scatter(*det, s=19, c=A)
write("orbit")
