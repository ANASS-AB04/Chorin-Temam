"""TP4 - Partie 2 : figures et tableaux, à partir de results/.

    python3 scripts/plots.py                 tout
    python3 scripts/plots.py q3 q6           seulement ces questions

Une figure dont les données manquent est sautée. Dossiers : variables RES et FIG.
"""
import os
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.colors import LinearSegmentedColormap, LogNorm, SymLogNorm

sys.path.insert(0, os.path.dirname(__file__))
import ghia

RES, FIG = os.environ.get("RES", "results"), os.environ.get("FIG", "figures")
BLEU, ORANGE, VERT = "#2a78d6", "#eb6834", "#1baf7a"
RAMPE3 = ["#84b9f3", "#257de0", "#0e3d7e"]
RAMPE4 = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#fcfcfb"
SEQ = LinearSegmentedColormap.from_list("seq", ["#f0f5fc", "#86b6ef", "#2a78d6", "#0d366b"])
DIV = LinearSegmentedColormap.from_list("div", ["#104281", "#2a78d6", "#f0efec", "#e34948", "#8c1f1f"])
plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK2, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.8, "lines.markersize": 6, "legend.frameon": False,
    "legend.fontsize": 9, "font.size": 10, "axes.titlesize": 10.5,
})
REYNOLDS, DTS = [100, 400, 1000], ["0.04", "0.02", "0.01", "0.005"]


def chemin(tag, f="resume.txt"):
    return f"{RES}/{tag}/{f}"


def manque(*tags):
    absents = [t for t in tags if not os.path.exists(chemin(t))]
    if absents:
        print(f"  (sauté : il manque {', '.join(absents)})")
    return bool(absents)


def resume(tag):
    with open(chemin(tag)) as f:
        return {a: float(b) for a, b in (ligne.split() for ligne in f if ligne.strip())}


def hist(tag):
    with open(chemin(tag, "hist.txt")) as f:
        noms = f.readline().lstrip("#").split()
    d = np.atleast_2d(np.loadtxt(chemin(tag, "hist.txt")))
    return {c: d[:, i] for i, c in enumerate(noms)}


def instants(tag):
    d = np.atleast_2d(np.loadtxt(chemin(tag, "instants.txt")))
    return d[:, 0].astype(int), d[:, 1]


def champs(tag, k):
    d = np.loadtxt(chemin(tag, f"champs_{k}.txt"))
    N = int(round(np.sqrt(len(d))))
    return [d[:, i].reshape(N, N) for i in range(6)]


def carte(ax, titre=""):
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_xticks([0, 0.5, 1])
    ax.set_yticks([0, 0.5, 1])
    ax.set_title(titre)


def enregistrer(fig, nom):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(f"{FIG}/{nom}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  {FIG}/{nom}.png")


def q1():
    if not os.path.exists(f"{RES}/infsup/beta.txt"):
        return print("  (sauté : lancer make infsup)")
    b = np.loadtxt(f"{RES}/infsup/beta.txt")
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4), layout="constrained")
    for ax, fl, nom in zip(axes, (0, 3), ("défaut (flags=0)", "flags=3")):
        for t in np.loadtxt(f"{RES}/infsup/maillage_flags{fl}.txt").reshape(-1, 3, 2):
            plat = np.all(np.any((t < 1e-9) | (t > 1 - 1e-9), axis=1))
            ax.add_patch(plt.Polygon(t, fc=ORANGE if plat else "none", ec=INK2, lw=0.8))
        s = b[b[:, 0] == fl]
        carte(ax, rf"{nom} : $\beta_h^2$ = {s[-1, 2]:.3f}  (n = {int(s[-1, 1])})")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
    enregistrer(fig, "q1_maillage")


def q2():
    tags = ["Re100_n32_dt0.02", "Re100_n32_dt0.02_etape3-2", "Re100_n32_dt0.02_etape3-3"]
    if manque(*tags):
        return
    print("  Variantes de l'étape 3 (Re = 100, n = 32, dt = 0.02)")
    print("  variante                  div faible   div hors coins   glissement   fuite u.n    u1 min")
    for t, nom in zip(tags, ["projection L2, u.n = 0", "projection L2 sans CL", "interpolation nodale"]):
        r = resume(t)
        print(f"  {nom:24s}  {r['faibU']:.4f}       {r['divUh']:.4f}           {r['glis']:.4f}       "
              f"{r['fuite']:.2e}     {r['umin']:.5f}")


def lignes(ax, x, y, psi, npos=True):
    if psi.min() < -1e-12:
        ax.contour(x, y, psi, np.linspace(psi.min(), 0, 12)[1:-1], colors=INK2, linewidths=0.7, linestyles="solid")
    pos = [v for v in (1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 1.5e-3) if v < psi.max()]
    if npos and pos:
        ax.contour(x, y, psi, pos, colors="#c22f2e", linewidths=0.8)


def q3():
    tag = "Re400_n64_dt0.01"
    if manque(tag):
        return
    ks, ts = instants(tag)
    choix = [np.argmin(abs(ts - t)) for t in (1, 5, 10)] + [len(ts) - 1]
    d = [champs(tag, ks[i]) for i in choix]
    fig, axes = plt.subplots(2, 4, figsize=(13, 6.4), layout="constrained")
    pm = max(abs(c[4]).max() for c in d)
    for ax in axes.flat:
        ax.grid(False)
    for j, (c, i) in enumerate(zip(d, choix)):
        x, y, u, v, p, psi = c
        a = axes[0, j].pcolormesh(x, y, np.hypot(u, v), cmap=SEQ, vmin=0, vmax=1, shading="gouraud")
        lignes(axes[0, j], x, y, psi)
        carte(axes[0, j], f"t = {ts[i]:.3g}")
        b = axes[1, j].pcolormesh(x, y, p, cmap=DIV, norm=SymLogNorm(0.02, vmin=-pm, vmax=pm), shading="gouraud")
        carte(axes[1, j])
    fig.colorbar(a, ax=axes[0], shrink=0.85, label=r"$|u_h|$")
    fig.colorbar(b, ax=axes[1], shrink=0.85, label=r"$p_h$ (symlog)")
    enregistrer(fig, "q3_champs")


def q4():
    tags = [f"Re{r}_n64_dt0.01" for r in REYNOLDS]
    if not manque(*tags):
        fig, axes = plt.subplots(1, 3, figsize=(11.5, 4), layout="constrained")
        for ax, t, r in zip(axes, tags, REYNOLDS):
            x, y, *_, psi = champs(t, instants(t)[0][-1])
            lignes(ax, x, y, psi)
            s = resume(t)
            ax.plot(s["xc"], s["yc"], "o", color=BLEU, ms=6)
            carte(ax, f"Re = {r}\ncentre ({s['xc']:.3f} ; {s['yc']:.3f}), " + rf"$\psi_{{min}}$ = {s['psimin']:.4f}")
        enregistrer(fig, "q4_reynolds")

        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), layout="constrained")
        for t, r, col, m in zip(tags, REYNOLDS, RAMPE3, "os^"):
            a, b = np.loadtxt(chemin(t, "profil_u.txt")), np.loadtxt(chemin(t, "profil_v.txt"))
            axes[0].plot(a[:, 1], a[:, 0], color=col, label=f"CT, Re = {r}")
            axes[0].plot(ghia.U[:, ghia.COL[r]], ghia.U[:, 0], m, mfc=SURF, mec=col, mew=1.3, label=f"Ghia, Re = {r}")
            axes[1].plot(b[:, 0], b[:, 1], color=col)
            if ghia.V is not None:
                axes[1].plot(ghia.V[:, 0], ghia.V[:, ghia.COL[r]], m, mfc=SURF, mec=col, mew=1.3)
        axes[0].set(xlabel=r"$u_1(0.5, y)$", ylabel="y")
        axes[1].set(xlabel="x", ylabel=r"$u_2(x, 0.5)$")
        axes[0].legend(loc="lower right")
        enregistrer(fig, "q4_ghia")

    td = [f"Re1000_n32_dt{d}" for d in DTS]
    tr = {r: [f"Re{r}_n32_dt{d}" for d in DTS] for r in REYNOLDS}
    th = [f"Re100_n{n}_dt0.01" for n in (16, 32, 48, 64)]
    if manque(*td, *sum(tr.values(), []), *th):
        return
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3), layout="constrained")
    for t, d, col in zip(td, DTS, RAMPE4):
        a = np.loadtxt(chemin(t, "profil_u.txt"))
        axes[0].plot(a[:, 1], a[:, 0], color=col, label=rf"$\Delta t$ = {d}")
    axes[0].plot(ghia.U[:, 3], ghia.U[:, 0], "o", mfc=SURF, mec=INK, mew=1.1, ms=5, label="Ghia")
    axes[0].set(xlabel=r"$u_1(0.5, y)$", ylabel="y", title="(a) Re = 1000, n = 32")
    axes[0].legend(loc="lower right")
    for r, col, m in zip(REYNOLDS, RAMPE3, "os^"):
        axes[1].plot([float(d) for d in DTS], [resume(t)["Eu"] for t in tr[r]], m + "-", color=col, label=f"Re = {r}")
    axes[1].axhline(0.044503, color=INK2, lw=1, ls="--")
    axes[1].text(0.041, 0.044503, "référence Re = 1000", ha="right", va="bottom", fontsize=8.5, color=INK2)
    axes[1].set(xlabel=r"$\Delta t$", ylabel="E(T)", title=r"(b) énergie finale et $\Delta t$, n = 32")
    axes[1].set_xlim(left=0)
    axes[1].set_ylim(0, 0.05)
    axes[1].legend(loc="lower right")
    ns = np.array([16, 32, 48, 64])
    axes[2].plot(1/ns, [resume(t)["umin"] for t in th], "o-", color=BLEU)
    axes[2].set(xlabel="h = 1/n", ylabel=r"$\min_y\ u_1(0.5, y)$", title=r"(c) Re = 100, $\Delta t$ = 0.01")
    axes[2].set_xlim(left=0)
    enregistrer(fig, "q4_dt_h")


def q5():
    tc, tr = [f"Re100_n32_dt{d}" for d in DTS], [f"Re100_n32_dt{d}_regul" for d in DTS]
    if manque(*tc, *tr):
        return
    dt = np.array([float(d) for d in DTS])
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3), layout="constrained")
    d = np.loadtxt(chemin("Re100_n32_dt0.01", "divw.txt"))
    tri = mtri.Triangulation(d[:, 0], d[:, 1], np.arange(len(d)).reshape(-1, 3))
    im = axes[0].tripcolor(tri, np.maximum(abs(d[:, 2]), 1e-12), cmap=SEQ, shading="gouraud",
                           norm=LogNorm(1e-4, 10))
    carte(axes[0], r"(a) $|\nabla\cdot u^{n+1/2}|$, $\Delta t$ = 0.01")
    fig.colorbar(im, ax=axes[0], shrink=0.85)
    h = hist("Re100_n32_dt0.01")
    for c, lab, col, ls in [("faibW", "faible, $u^{n+1/2}$", BLEU, "-"), ("faibU", "faible, $u^{n+1}$", BLEU, "--"),
                            ("divWh", "hors coins, $u^{n+1/2}$", ORANGE, "-"),
                            ("divUh", "hors coins, $u^{n+1}$", ORANGE, "--")]:
        axes[1].semilogy(h["t"], h[c], ls, color=col, label=lab)
    axes[1].set(xlabel="t", title=r"(b) évolution, $\Delta t$ = 0.01")
    axes[1].set_ylim(top=axes[1].get_ylim()[1]*8)
    axes[1].legend(ncol=2, loc="upper right")
    for tags, nom, col, m in [(tc, "couvercle constant", BLEU, "o"), (tr, "couvercle régularisé", ORANGE, "s")]:
        e = np.array([resume(t)["divWh"] for t in tags])
        axes[2].loglog(dt, e, m + "-", color=col, label=f"{nom} (pente {np.polyfit(np.log(dt), np.log(e), 1)[0]:.2f})")
    axes[2].loglog(dt, 0.7*e[-1]*(dt/dt[-1])**0.75, "--", color=MUTED, lw=1.2, label="pente 3/4")
    axes[2].set_xticks(dt, DTS)
    axes[2].minorticks_off()
    axes[2].set(xlabel=r"$\Delta t$", title=r"(c) $\|\nabla\cdot u^{n+1/2}\|$ hors coins")
    axes[2].legend(loc="upper left")
    enregistrer(fig, "q5_divergence")

    def nb(v):
        return f"{v:.2e}".replace(".", "{,}").replace("e-0", "\\cdot10^{-").replace("e+0", "\\cdot10^{") + "}"
    os.makedirs(f"{RES}/tables", exist_ok=True)
    with open(f"{RES}/tables/divergence.tex", "w") as f:
        f.write("\\begin{tabular}{l c cc cc cc}\n\\toprule\n & & \\multicolumn{2}{c}{faible} & "
                "\\multicolumn{2}{c}{sur $\\Omega$} & \\multicolumn{2}{c}{hors coins} \\\\\n"
                "couvercle & $\\Delta t$ & $u^{n+1/2}$ & $u^{n+1}$ & $u^{n+1/2}$ & $u^{n+1}$ & $u^{n+1/2}$ & $u^{n+1}$ \\\\\n\\midrule\n")
        for tags, nom in [(tc, "constant"), (tr, "régularisé")]:
            for t, dd in zip(tags, DTS):
                r = resume(t)
                f.write(f"{nom} & {dd.replace('.', '{,}')} & " + " & ".join(
                    f"${nb(r[c])}$" for c in ("faibW", "faibU", "divW", "divU", "divWh", "divUh")) + " \\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    print(f"  {RES}/tables/divergence.tex")


def q6():
    tr = [f"Re{r}_n32_dt0.005" for r in REYNOLDS]
    td = [f"Re1000_n32_dt{d}" for d in DTS]
    if manque(*tr, *td):
        return
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.3), layout="constrained")
    for t, r, col in zip(tr, REYNOLDS, RAMPE3):
        h = hist(t)
        axes[0].plot(h["t"], h["Eu"], color=col, label=f"Re = {r}")
        axes[1].loglog(h["t"], h["Eu"], color=col, label=f"Re = {r}")
        axes[1].loglog(h["t"], (2 - np.sqrt(2))/np.sqrt(np.pi)*np.sqrt(h["t"]/r), "--", color=MUTED, lw=1)
    axes[0].set(xlabel="t", ylabel="E(t)", title=r"(a) n = 32, $\Delta t$ = 0.005")
    axes[0].legend(loc="lower right")
    axes[1].set_xlim(0.01, 2)
    axes[1].set_ylim(5e-4, 5e-2)
    axes[1].plot([], [], "--", color=MUTED, lw=1, label=r"$0.33\sqrt{\nu t}$")
    axes[1].set(xlabel="t", title="(b) démarrage")
    axes[1].legend(loc="upper left")
    for t, d, col in zip(td, DTS, RAMPE4):
        h = hist(t)
        axes[2].plot(h["t"], h["Eu"], color=col, label=rf"$\Delta t$ = {d}")
    axes[2].axhline(0.044503, color=INK2, lw=1, ls="--", label="référence stationnaire")
    axes[2].set(xlabel="t", title="(c) Re = 1000")
    axes[2].legend(loc="lower right")
    enregistrer(fig, "q6_energie")
    print("  Bilan d'énergie final (n = 32)   Pcouv      Dvisq      Dnum       somme      stationnaire")
    for r in REYNOLDS:
        for d in DTS:
            s = resume(f"Re{r}_n32_dt{d}")
            print(f"    Re = {r:4d}, dt = {d:5s}          {s['Pcouv']:.6f}   {s['Dvisq']:.6f}   {s['Dnum']:.6f}   "
                  f"{s['Dvisq'] + s['Dnum']:.6f}   {'oui' if s['stationnaire'] else 'non (incr = %.1e)' % s['incr']}")


if __name__ == "__main__":
    toutes = {"q1": q1, "q2": q2, "q3": q3, "q4": q4, "q5": q5, "q6": q6}
    for q in sys.argv[1:] or toutes:
        print(q)
        toutes[q]()
