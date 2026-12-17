"""Generate a PDF from two runs compared to independent Sobol replicas or FullAuto."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

ELEMENTS = ("M11", "M12", "M21", "M22", "M33", "M34", "M43", "M44")


def fullauto_data(d, angles, depth):
    status = json.loads((d / "fullauto_status.json").read_text())
    if (
        status["status"] != "converged"
        or status["target_depth"] != depth
        or not status["coherent"]
        or status["method"] != "po"
    ):
        raise ValueError(f"{d}: expected converged coherent PO with the same depth")
    mueller = np.loadtxt(d / "mueller_fullauto.dat", skiprows=1)
    confidence = np.loadtxt(d / "all_mueller_confidence.csv", delimiter=",", skiprows=1)
    np.testing.assert_array_equal(mueller[:, 0], angles)
    np.testing.assert_array_equal(confidence[:, 0], angles)
    z = mueller[:, [2, 3, 6, 7, 12, 13, 16, 17]]
    if not np.isfinite(z).all() or np.any(z[:, 0] <= 0):
        raise ValueError(f"{d}: invalid FullAuto reference")
    return z, 100 * confidence[:, 1]


def wall_time(folder):
    # GNU time -f 'real %e rss_KiB %M' -o "${folder}.time"
    fields = Path(str(folder) + ".time").read_text().split()
    if fields[0] != "real" or float(fields[1]) <= 0:
        raise ValueError(f"{folder}: missing elapsed seconds")
    return float(fields[1])


def grid_check(folders, fullauto, verify, inks):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    fig.subplots_adjust(left=0.116, right=0.965, top=0.80, bottom=0.22, wspace=0.34, hspace=0.57)
    fig.text(0.055, 0.939, "Полное время и проверка сходимости", fontsize=20, weight="bold")
    fig.text(
        0.055,
        0.889,
        "Оранжевый участок показывает время одного дополнительного расчёта на более плотной сетке без записи второй Т-матрицы.",
        fontsize=10,
    )
    for k, (run, direct, check) in enumerate(zip(folders, fullauto, verify)):
        s, u = [json.loads((d / "run.json").read_text()) for d in (run, check)]
        if any(
            s[key] != u[key]
            for key in ("ka", "depth", "height_diameter_um", "index", "wavelength_um")
        ):
            raise ValueError("Grid comparison requires matching physical settings")
        a, b = axes[:, k]
        base, ref, test = map(wall_time, (run, direct, check))
        a.set_title(
            f"ka = {s['ka']:g}    ·    {s['device'].replace('NVIDIA GeForce ', '')}",
            weight="bold",
            pad=10,
        )
        a.barh([2, 1, 0], [ref, base, base], height=0.57, color=[inks[0], inks[2], inks[2]])
        a.barh([0], [test], left=base, height=0.57, color=inks[1])
        for i, v in enumerate([base + test, base, ref]):
            a.text(v + 0.025 * ref, i, f"{v:.2f} с", va="center", weight="bold")
        a.set_yticks([0, 1, 2], ["С проверкой", "Т-матрица", "FullAuto"])
        a.set_xlim(0, 1.30 * max(ref, base + test))
        a.set_xlabel("Полное время, с")
        a.grid(axis="x", alpha=0.20)
        a.set_axisbelow(True)
        x, y = [np.loadtxt(d / "mueller.csv", delimiter=",", skiprows=1) for d in (run, check)]
        np.testing.assert_array_equal(x[:, 0], y[:, 0])
        t = x[:, 0]
        err = 100 * abs(x[:, 1] / y[:, 1] - 1)
        j = err.argmax()
        b.plot(t, err, color=inks[2], lw=1.55)
        b.plot(t[j], err[j], "o", color=inks[2], ms=5, clip_on=False)
        b.annotate(
            f"{err[j]:.2f}% при {t[j]:g}°",
            (t[j], err[j]),
            xytext=(-4 if t[j] > 90 else 4, 9),
            textcoords="offset points",
            ha="right" if t[j] > 90 else "left",
            weight="bold",
        )
        b.set_title(
            f"Порядки входа и выхода     {s['lin']} / {s['lout']}  →  {u['lin']} / {u['lout']}",
            fontsize=11,
            pad=8,
        )
        b.set_ylabel("Изменение M₁₁, %")
        b.set_xlabel("Угол рассеяния, градусы")
        b.set_xticks(np.arange(0, 181, 30))
        b.set_xlim(0, 180)
        b.set_ylim(0, 1.42 * err[j])
        b.grid(alpha=0.21)
        fig.text(
            0.083 + 0.485 * k,
            0.114,
            f"Ускорение на выбранной сетке {ref / base:.2f}×    •    с проверкой {ref / (base + test):.2f}×",
            weight="bold",
            fontsize=10,
        )
    fig.text(
        0.056,
        0.067,
        "Для Т-матрицы учтены запуск, построение, запись и усреднение. FullAuto включает адаптивную проверку. Время подбора сетки исключено.",
        fontsize=9,
    )
    fig.text(
        0.056,
        0.037,
        "Изменение равно 100 |M₁₁(основная сетка) / M₁₁(уточнённая сетка) − 1|. Глубина трассировки в обоих запусках одинакова.",
        fontsize=9,
    )
    return fig


def plot(folders, out, fullauto=None, csv=None, verify=None):
    rows = []
    comparison = "FullAuto" if fullauto else "прямое усреднение"
    depth = json.loads((folders[0] / "run.json").read_text())["depth"]
    inks = "#19324D", "#CA552A", "#397568"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": inks[0],
            "axes.labelcolor": inks[0],
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.edgecolor": "#A6B4C0",
            "xtick.color": "#314B62",
            "ytick.color": "#314B62",
            "pdf.fonttype": 42,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    fig.subplots_adjust(left=0.085, right=0.97, top=0.81, bottom=0.18, wspace=0.24, hspace=0.22)
    fig.text(0.055, 0.939, f"MBS-fast • Т-матрица и {comparison}", fontsize=20, weight="bold")
    fig.text(
        0.055,
        0.892,
        f"Столбик SciIce    /    n = 1,3116    /    λ = 0,532 мкм    /    глубина трассировки {depth}    /    когерентная физическая оптика",
        fontsize=11,
    )
    fig2, bx = plt.subplots(4, 2, figsize=(12, 9), sharex=True)
    fig2.subplots_adjust(left=0.08, right=0.97, top=0.855, bottom=0.105, wspace=0.20, hspace=0.27)
    fig2.text(0.055, 0.94, "Поляризация после усреднения", fontsize=20, weight="bold")
    fig2.text(
        0.055,
        0.9,
        "Каждый элемент разделён на собственный M₁₁ метода. Сплошная линия соответствует Т-матрице, точки — прямому расчёту.",
        fontsize=10,
    )
    for k, d in enumerate(folders):
        s = json.loads((d / "run.json").read_text())
        x = np.loadtxt(d / "mueller.csv", delimiter=",", skiprows=1)
        t, y = x[:, 0], x[:, 1:]
        if y.shape[1] == 16:
            y = y[:, [0, 1, 4, 5, 10, 11, 14, 15]]
        if s["depth"] != depth:
            raise ValueError("Both runs must use the same reflection depth")
        if fullauto:
            z, se = fullauto_data(fullauto[k], t, depth)
            direct_label = "FullAuto"
        else:
            v = np.load(d / "replicas.npy")
            if v.shape[2] == 16:
                v = v[:, :, [0, 1, 4, 5, 10, 11, 14, 15]]
            z = v.mean(0)
            se = 100 * v[:, :, 0].std(axis=0, ddof=1) / np.sqrt(len(v)) / z[:, 0]
            direct_label = f"Прямое, {s['reference_count']:,} ориентаций".replace(",", " ")
        err = 100 * abs(y[:, 0] / z[:, 0] - 1)
        delta = 100 * abs(y - z) / z[:, :1]
        rows.append(np.column_stack((np.full_like(t, s["ka"]), t, y, z, delta, se)))
        j = err.argmax()
        a, c = ax[:, k]
        a.set_title(
            f"ka = {s['ka']:g}     ·     L (выход / вход) = {s['lout']} / {s['lin']}",
            weight="bold",
            pad=10,
        )
        a.semilogy(
            t,
            z[:, 0],
            lw=3.0,
            color=inks[0],
            label=direct_label,
        )
        a.semilogy(t, y[:, 0], color=inks[1], lw=1.6, ls="--", label="Через Т-матрицу")
        a.legend(loc="upper right", framealpha=1, fontsize=9)
        a.set_ylabel("M₁₁, мкм²/ср")
        c.plot(t, err, color=inks[1], lw=1.6)
        c.fill_between(
            t,
            0,
            se,
            color="#BFD5E4",
            alpha=0.7,
            label="Оценка FullAuto, 95%" if fullauto else "Стандартная ошибка прямого среднего",
        )
        c.axhline(1, lw=0.85, color="#6B7987", ls="--")
        c.plot(t[j], err[j], "o", color=inks[1], ms=5)
        c.annotate(
            f"{err[j]:.2f}% при {j}°",
            (t[j], err[j]),
            xytext=(-5 if j > 88 else 5, 19),
            textcoords="offset points",
            ha="right" if j > 88 else "left",
            weight="bold",
            fontsize=10,
        )
        c.set_ylim(0, 1.39 * max(err[j], 1))
        c.set_ylabel("Расхождение M₁₁, %")
        c.set_xlabel("Угол рассеяния, градусы")
        for q in (a, c):
            q.grid(alpha=0.21)
            q.set_xlim(0, 180)
            q.set_xticks(np.arange(0, 181, 30))
        w = np.sin(np.deg2rad(t))
        integral = 100 * np.dot(w, abs(y[:, 0] - z[:, 0])) / np.dot(w, z[:, 0])
        fig.text(
            0.065 + 0.49 * k,
            0.099,
            f"Интегральное {integral:.3f}%     •     Назад {err[-1]:.3f}%     •     Вперёд {err[0]:.3f}%",
            fontsize=10,
            weight="bold",
        )
        for i, series in enumerate(
            [
                [(1, 12, 1), (2, 21, 1)],
                [(3, 22, 1), (4, 33, 1)],
                [(5, 34, 1), (6, 43, -1)],
                [(7, 44, 1)],
            ]
        ):
            q = bx[i, k]
            if i == 0:
                q.set_title(f"ka = {s['ka']:g}", weight="bold")
            for n, (ix, label, sign) in enumerate(series):
                q.plot(
                    t,
                    sign * y[:, ix] / y[:, 0],
                    lw=1.6,
                    color=inks[n],
                    label=("−" if sign < 0 else "") + f"M{label} / M11",
                )
                q.plot(t[::5], sign * z[::5, ix] / z[::5, 0], ".", ms=4, color=inks[n])
            q.legend(fontsize=8, framealpha=0.97, ncol=2)
            q.set_xticks(np.arange(0, 181, 30))
            q.set_xlim(0, 180)
            q.grid(alpha=0.21)
            if i == 3:
                q.set_xlabel("Угол рассеяния, градусы")
    fig.text(
        0.085,
        0.062,
        "Расхождение равно 100 |M₁₁(Т) / M₁₁(FullAuto) − 1|. Голубая область показывает поточечную оценку статистической ошибки FullAuto (95%)."
        if fullauto
        else "Расхождение равно 100 |M₁₁(Т) / M₁₁(прямое) − 1|. Голубая область показывает одну стандартную ошибку прямого среднего по 8 сериям.",
        fontsize=9,
    )
    fig.text(
        0.085,
        0.035,
        "Интегральная метрика равна сумме модулей разностей, делённой на сумму прямых значений. Обе суммы взвешены по sin θ.",
        fontsize=9,
    )
    fig2.text(
        0.08,
        0.03,
        "Элементы M₁₂ и M₂₁, а также M₃₄ и −M₄₃ вычислены независимо. Расхождение в паре показывает нарушение взаимности в приближении.",
        fontsize=9,
    )
    if csv:
        names = ["ka", "theta_deg"]
        for label in ("T", "direct", "abs_delta_pct_direct_M11"):
            names.extend(f"{label}_{e}" for e in ELEMENTS)
        names.append("direct_M11_estimated95_pct" if fullauto else "direct_M11_se_pct")
        np.savetxt(
            csv, np.vstack(rows), delimiter=",", fmt="%.12g", header=",".join(names), comments=""
        )
    with PdfPages(out) as pdf:
        pdf.savefig(fig)
        pdf.savefig(fig2)
        if verify:
            pdf.savefig(grid_check(folders, fullauto, verify, inks))
    plt.close("all")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folders", type=Path, nargs=2)
    p.add_argument("--pdf", type=Path, required=True)
    p.add_argument("--fullauto", type=Path, nargs=2, help="two FullAuto runs in matching order")
    p.add_argument("--csv", type=Path)
    p.add_argument(
        "--verify", type=Path, nargs=2, help="finer runs, requires elapsed .time files for all runs"
    )
    args = p.parse_args()
    if args.verify and not args.fullauto:
        p.error("--verify requires --fullauto")
    plot(args.folders, args.pdf, args.fullauto, args.csv, args.verify)
