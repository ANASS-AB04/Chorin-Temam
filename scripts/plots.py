"""TP4 - Parties 2 et 3 : figures et tableaux, à partir de results/.

    python3 scripts/plots.py                 tout
    python3 scripts/plots.py q3 q6 p3q5      seulement ces questions

Les figures q* (partie 2) ne montrent que Chorin-Temam ; les figures p3_* comparent les deux méthodes.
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


def existe(*tags):
    return all(os.path.exists(chemin(t)) for t in tags)


def nb(v):
    """Nombre au format LaTeX français, 3 chiffres significatifs : 1,23 x 10^-4."""
    if v == 0:
        return "$0$"
    m, e = f"{v:.2e}".split("e")
    return "$" + m.replace(".", "{,}") + f"\\cdot10^{{{int(e)}}}$"


def table(nom, lignes):
    os.makedirs(f"{RES}/tables", exist_ok=True)
    with open(f"{RES}/tables/{nom}.tex", "w") as f:
        f.write("\n".join(lignes) + "\n")
    print(f"  {RES}/tables/{nom}.tex")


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
    noms = ["projection $L^2$, $u\\cdot n = 0$", "projection $L^2$ sans condition", "interpolation nodale"]
    lig = ["\\begin{tabular}{lccccc}", "\\toprule",
           "étape 3 & div. faible & div. hors coins & glissement & fuite $u\\cdot n$ & $\\min u_1(0{,}5;y)$ \\\\",
           "\\midrule"]
    for t, nom in zip(tags, noms):
        r = resume(t)
        lig.append(f"{nom} & {nb(r['faibU'])} & {nb(r['divUh'])} & {nb(r['glis'])} & {nb(r['fuite'])} & "
                   f"{r['umin']:.4f}".replace(".", "{,}") + " \\\\")
    table("etape3", lig + ["\\bottomrule", "\\end{tabular}"])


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
            axes[0].plot(a[:, 1], a[:, 0], color=col)
            axes[0].plot(ghia.U[:, ghia.COL[r]], ghia.U[:, 0], m, mfc=SURF, mec=col, mew=1.3)
            axes[1].plot(b[:, 0], b[:, 1], color=col)
            if ghia.V is not None:
                axes[1].plot(ghia.V[:, 0], ghia.V[:, ghia.COL[r]], m, mfc=SURF, mec=col, mew=1.3)
        axes[0].set(xlabel=r"$u_1(0.5, y)$", ylabel="y")
        axes[1].set(xlabel="x", ylabel=r"$u_2(x, 0.5)$")
        poignees = [plt.Line2D([], [], color=c, marker=m, mfc=SURF, label=f"Re = {r}")
                    for r, c, m in zip(REYNOLDS, RAMPE3, "os^")]
        poignees += [plt.Line2D([], [], color=INK2, label=r"CT, $\Delta t$ = 0.01"),
                     plt.Line2D([], [], color=INK2, ls="none", marker="o", mfc=SURF, label="Ghia (symboles)")]
        axes[0].legend(handles=poignees, loc="lower right")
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
    axes[2].plot(1/ns, [resume(t)["umin"] for t in th], "o-", color=BLEU, label=r"$\Delta t$ = 0.01, n = 16 à 64")
    for t, d, col in zip(tr[100], DTS, RAMPE4):
        axes[2].axhline(resume(t)["umin"], color=col, lw=1, ls="--")
        axes[2].text(0.084, resume(t)["umin"], rf"$\Delta t$ = {d}, n = 32", ha="right", va="bottom", fontsize=8, color=INK2)
    axes[2].set(xlabel="h = 1/n", ylabel=r"$\min_y\ u_1(0.5, y)$", title="(c) Re = 100 : effet de h et de $\\Delta t$")
    axes[2].set_xlim(0, 0.085)
    axes[2].legend(loc="center left")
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
    for c, lab, col, ls in [("faibW", "faible, $u^{n+1/2}$", "#0e3d7e", "-"), ("faibU", "faible, $u^{n+1}$", "#0e3d7e", "--"),
                            ("divWh", "hors coins, $u^{n+1/2}$", "#84b9f3", "-"),
                            ("divUh", "hors coins, $u^{n+1}$", "#84b9f3", "--")]:
        axes[1].semilogy(h["t"], h[c], ls, color=col, label=lab)
    axes[1].set(xlabel="t", title=r"(b) évolution, $\Delta t$ = 0.01")
    axes[1].set_ylim(top=axes[1].get_ylim()[1]*8)
    axes[1].legend(ncol=2, loc="upper right")
    for tags, nom, col, m in [(tc, "couvercle constant", "#0e3d7e", "o"), (tr, "couvercle régularisé", "#84b9f3", "s")]:
        e = np.array([resume(t)["divWh"] for t in tags])
        axes[2].loglog(dt, e, m + "-", color=col, label=f"{nom} (pente {np.polyfit(np.log(dt), np.log(e), 1)[0]:.2f})")
    axes[2].loglog(dt, 0.7*e[-1]*(dt/dt[-1])**0.75, "--", color=MUTED, lw=1.2, label="pente 3/4")
    axes[2].set_xticks(dt, DTS)
    axes[2].minorticks_off()
    axes[2].set(xlabel=r"$\Delta t$", title=r"(c) $\|\nabla\cdot u^{n+1/2}\|$ hors coins")
    axes[2].legend(loc="center left")
    enregistrer(fig, "q5_divergence")

    os.makedirs(f"{RES}/tables", exist_ok=True)
    with open(f"{RES}/tables/divergence.tex", "w") as f:
        f.write("\\begin{tabular}{l c cc cc cc}\n\\toprule\n & & \\multicolumn{2}{c}{faible} & "
                "\\multicolumn{2}{c}{sur $\\Omega$} & \\multicolumn{2}{c}{hors coins} \\\\\n"
                "couvercle & $\\Delta t$ & $u^{n+1/2}$ & $u^{n+1}$ & $u^{n+1/2}$ & $u^{n+1}$ & $u^{n+1/2}$ & $u^{n+1}$ \\\\\n\\midrule\n")
        for tags, nom in [(tc, "constant"), (tr, "régularisé")]:
            for t, dd in zip(tags, DTS):
                r = resume(t)
                f.write(f"{nom} & {dd.replace('.', '{,}')} & " + " & ".join(
                    nb(r[c]) for c in ("faibW", "faibU", "divW", "divU", "divWh", "divUh")) + " \\\\\n")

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


# ====================================================================== partie 3

def p3q3():
    """Validation du couplé à Re = 1000 (n = 64) : valeurs de référence confirmées (page Notus)."""
    t = "Re1000_n64_dt0.05_couple"
    if manque(t):
        return
    s = resume(t)
    print(f"  couplé, Re = 1000, n = 64 : E = {s['Eu']:.6f} (Bruneau-Saad : 0.044503), centre ({s['xc']:.4f} ; "
          f"{s['yc']:.4f}) (Botella-Peyret : 0.5308 ; 0.5652), psi_min = {s['psimin']:.6f}, "
          f"min u1(0.5,y) = {s['umin']:.5f} en y = {s['yumin']:.3f}, stationnaire : {'oui' if s['stationnaire'] else 'non'}")
    lig = ["\\begin{tabular}{lcc}", "\\toprule", "& couplé, $n = 64$ & référence \\\\", "\\midrule",
           f"énergie cinétique $E$ & {s['Eu']:.5f} & 0{{,}}04450 (Bruneau--Saad) \\\\".replace("0.", "0{,}"),
           f"centre du tourbillon & ({s['xc']:.3f} ; {s['yc']:.3f}) & (0{{,}}531 ; 0{{,}}565) (Botella--Peyret) \\\\".replace("0.", "0{,}"),
           f"$\\psi_{{\\min}}$ & {s['psimin']:.5f} & -- \\\\".replace("0.", "0{,}"),
           f"$\\min_y u_1(0{{,}}5;y)$ & {s['umin']:.4f} ($y = {s['yumin']:.3f}$) & -- \\\\".replace("0.", "0{,}"),
           "\\bottomrule", "\\end{tabular}"]
    table("validation_couple", lig)


def p3_profils():
    """Profils sur les axes médians : CT, couplé et Ghia (partie 3, questions 3 et 5)."""
    tags = [(f"Re{r}_n64_dt0.01", f"Re{r}_n64_dt0.05_couple") for r in REYNOLDS]
    if manque(*sum(tags, ())):
        return
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), layout="constrained")
    for (tc, tk), r, col, m in zip(tags, REYNOLDS, RAMPE3, "os^"):
        for t, ls, c in ((tc, "-", col), (tk, "--", ORANGE)):
            a, b = np.loadtxt(chemin(t, "profil_u.txt")), np.loadtxt(chemin(t, "profil_v.txt"))
            axes[0].plot(a[:, 1], a[:, 0], ls, color=c, lw=1.6)
            axes[1].plot(b[:, 0], b[:, 1], ls, color=c, lw=1.6)
        axes[0].plot(ghia.U[:, ghia.COL[r]], ghia.U[:, 0], m, mfc=SURF, mec=INK, mew=1.1, ms=5.5)
        if ghia.V is not None:
            axes[1].plot(ghia.V[:, 0], ghia.V[:, ghia.COL[r]], m, mfc=SURF, mec=INK, mew=1.1, ms=5.5)
    axes[0].set(xlabel=r"$u_1(0.5, y)$", ylabel="y")
    axes[1].set(xlabel="x", ylabel=r"$u_2(x, 0.5)$")
    poignees = [plt.Line2D([], [], color=c, label=f"CT, Re = {r}") for r, c in zip(REYNOLDS, RAMPE3)]
    poignees += [plt.Line2D([], [], color=ORANGE, ls="--", label="couplé")]
    poignees += [plt.Line2D([], [], color=INK, ls="none", marker=m, mfc=SURF, label=f"Ghia, Re = {r}")
                 for r, m in zip(REYNOLDS, "os^")]
    axes[0].legend(handles=poignees, loc="lower right", fontsize=8.5)
    enregistrer(fig, "p3_profils")


def p3q6():
    """Incompressibilité des deux méthodes (Re = 100, n = 32, dt = 0.02)."""
    tags = {"constant": ("Re100_n32_dt0.02", "Re100_n32_dt0.02_couple"),
            "régularisé": ("Re100_n32_dt0.02_regul", "Re100_n32_dt0.02_regul_couple")}
    if manque(*sum(tags.values(), ())):
        return
    lig = ["\\begin{tabular}{llccc}", "\\toprule",
           "couvercle & champ & faible & sur $\\Omega$ & hors coins \\\\", "\\midrule"]
    for nom, (tc, tk) in tags.items():
        c, k = resume(tc), resume(tk)
        lig.append(f"{nom} & CT, $u^{{n+1/2}}$ & {nb(c['faibW'])} & {nb(c['divW'])} & {nb(c['divWh'])} \\\\")
        lig.append(f" & CT, $u^{{n+1}}$ & {nb(c['faibU'])} & {nb(c['divU'])} & {nb(c['divUh'])} \\\\")
        lig.append(f" & couplé & {nb(k['faibU'])} & {nb(k['divU'])} & {nb(k['divUh'])} \\\\")
        if nom == "constant":
            lig.append("\\addlinespace")
    table("divergence_comparaison", lig + ["\\bottomrule", "\\end{tabular}"])
    print("  couplé, Re = 100, dt = 0.5 : divergence hors coins en fonction de n :",
          ", ".join(f"n = {n} : {resume(f'Re100_n{n}_dt0.5_couple')['divUh']:.2e}" for n in (16, 32, 48, 64, 128)
                    if existe(f"Re100_n{n}_dt0.5_couple")))


def p3q5():
    tags = [(f"Re{r}_n64_dt0.01", f"Re{r}_n64_dt0.05_couple") for r in REYNOLDS]
    if manque(*sum(tags, ())):
        return
    fig, axes = plt.subplots(3, 3, figsize=(12, 11.5), layout="constrained")
    for ax in axes[:, :2].flat:
        ax.grid(False)
    for i, ((tc, tk), r) in enumerate(zip(tags, REYNOLDS)):
        x, y, u, v, p, psi = champs(tc, instants(tc)[0][-1])
        _, _, uk, vk, pk, psik = champs(tk, instants(tk)[0][-1])
        lev = np.linspace(min(psi.min(), psik.min()), 0, 10)[1:-1]
        axes[i, 0].contour(x, y, psi, lev, colors=BLEU, linewidths=0.9)
        axes[i, 0].contour(x, y, psik, lev, colors=ORANGE, linewidths=0.9, linestyles="dashed")
        carte(axes[i, 0], f"Re = {r} : lignes de courant")
        diff = np.maximum(np.hypot(u - uk, v - vk), 1e-6)
        im = axes[i, 1].pcolormesh(x, y, diff, cmap=SEQ, norm=LogNorm(1e-4, 1), shading="gouraud")
        carte(axes[i, 1], r"$|u_{CT} - u_{couplé}|$")
        fig.colorbar(im, ax=axes[i, 1], shrink=0.85)
        j = np.argmin(abs(y[:, 0] - 0.5))
        axes[i, 2].plot(x[j], p[j], color=BLEU, label="CT")
        axes[i, 2].plot(x[j], pk[j], "--", color=ORANGE, label="couplé")
        axes[i, 2].set(xlabel="x", ylabel=r"$p(x ; 0.5)$", title="pression sur l'axe y = 0.5")
        if i == 0:
            axes[i, 2].legend()
            axes[i, 0].plot([], [], color=BLEU, label="CT")
            axes[i, 0].plot([], [], "--", color=ORANGE, label="couplé")
            axes[i, 0].legend(loc="lower left", fontsize=8)
    enregistrer(fig, "p3_comparaison")


def mms_espace(m, dt):
    f = sorted([f"{RES}/mms/espace_m{m}_dt{dt}_n{k}.txt" for k in (8, 16, 32, 64)
                if os.path.exists(f"{RES}/mms/espace_m{m}_dt{dt}_n{k}.txt")], key=lambda c: int(c.split("_n")[-1][:-4]))
    return np.array([np.loadtxt(c) for c in f]) if f else None


def p3q7():
    ft = [f"{RES}/mms/temps_m{m}_n64.txt" for m in (0, 1)]
    if not all(os.path.exists(c) for c in ft):
        return print("  (sauté : lancer make mms)")
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), layout="constrained")
    for c, nom, col in zip(ft, ("CT", "couplé"), (BLEU, ORANGE)):
        d = np.loadtxt(c)
        axes[0].loglog(d[:, 0], d[:, 2], "o-", color=col, label=rf"{nom} : $\|u-u_h\|$")
        axes[0].loglog(d[:, 0], d[:, 5], "s--", color=col, mfc=SURF, label=rf"{nom} : $\|p-p_h\|$")
    dt = d[:, 0]
    for o, ls in ((1, "-"), (0.75, ":")):
        axes[0].loglog(dt, 0.5*d[-1, 2]*(dt/dt[-1])**o, ls, color=MUTED, lw=1, label=f"pente {o:g}")
    axes[0].set(xlabel=r"$\Delta t$", title=r"(a) temps : $n$ = 64, $\nu$ = 0.1, $T$ = 1")
    axes[0].legend(fontsize=8, ncol=2)
    for m, dtt, nom, col, ls in [(1, "1", "couplé", ORANGE, "--"), (0, "0.01", r"CT, $\Delta t$ = 0.01", BLEU, "-"),
                                 (0, "0.0025", r"CT, $\Delta t$ = 0.0025", "#0e3d7e", "-")]:
        e = mms_espace(m, dtt)
        if e is None:
            continue
        axes[1].loglog(e[:, 1], e[:, 5], "o" + ls, color=col, label=rf"{nom} : $\|u-u_h\|$")
        axes[1].loglog(e[:, 1], e[:, 8], "s" + ls, color=col, mfc=SURF, label=rf"{nom} : $\|p-p_h\|$")
        if m == 1:
            h = e[:, 1]
            axes[1].loglog(h, 0.5*e[-1, 5]*(h/h[-1])**3, ":", color=MUTED, lw=1, label="pente 3")
            axes[1].loglog(h, 0.5*e[-1, 8]*(h/h[-1])**2, "-.", color=MUTED, lw=1, label="pente 2")
    axes[1].set(xlabel="h", title="(b) espace : état stationnaire")
    axes[1].legend(fontsize=7.5, ncol=2)
    ok = False
    for r, col, mk in zip(REYNOLDS, RAMPE3, "os^"):
        tc, tk = [f"Re{r}_n32_dt{d}" for d in DTS], f"Re{r}_n32_dt0.02_couple"
        if not existe(*tc, tk):
            continue
        ok = True
        ek = resume(tk)["Eu"]
        x = r*np.array([float(d) for d in DTS])
        axes[2].loglog(x, [abs(resume(t)["Eu"] - ek)/ek for t in tc], mk + "-", color=col, label=f"Re = {r}")
    if ok:
        axes[2].loglog([2, 40], [0.01, 0.2], "--", color=MUTED, lw=1, label="pente 1")
        axes[2].set(xlabel=r"$Re\,\Delta t$", ylabel=r"$|E_{CT} - E_{couplé}| / E_{couplé}$",
                    title="(c) cavité, n = 32 : écart de CT au couplé")
        axes[2].legend(fontsize=8)
    enregistrer(fig, "p3_ordres")
    for c, nom in zip(ft, ("CT", "couplé")):
        d = np.loadtxt(c)
        o = np.log(d[:-1, 2:]/d[1:, 2:])/np.log(2)
        print(f"  {nom}, ordres en temps (dernière paire) : u {o[-1, 0]:.2f}, grad w {o[-1, 2]:.2f}, p {o[-1, 3]:.2f}, "
              f"p max {o[-1, 4]:.2f}, p intérieur {o[-1, 5]:.2f}, div w {o[-1, 6]:.2f}")


def bench():
    f = sorted([c for c in os.listdir(f"{RES}/bench") if c.startswith("bench_n")], key=lambda c: int(c[7:-4])) \
        if os.path.isdir(f"{RES}/bench") else []
    if not f:
        return None
    lig = []
    for c in f:
        with open(f"{RES}/bench/{c}") as g:
            lig += [l.split() for l in g if not l.startswith("#")]
    return {m: np.array([[float(v) for v in l[1:]] for l in lig if l[0] == m]) for m in ("CT-LU", "CT-GMRES", "couple")}


def p3q8():
    b = bench()
    if b is None:
        return print("  (sauté : lancer make bench, seul sur la machine)")
    noms = {"CT-LU": ("CT, LU", BLEU, "o-"), "CT-GMRES": ("CT, GMRES", "#0e3d7e", "^-"), "couple": ("couplé, LU", ORANGE, "s--")}
    ft = [f"{RES}/mms/temps_m{m}_n64.txt" for m in (0, 1)]
    k64 = np.where(b["couple"][:, 0] == 64)[0]
    avecmms = all(os.path.exists(c) for c in ft) and len(k64) > 0
    fig, axes = plt.subplots(1, 3 if avecmms else 2, figsize=(15 if avecmms else 10.5, 4.4), layout="constrained")
    for m, d in b.items():
        lab, col, st = noms[m]
        pente = np.polyfit(np.log(d[-3:, 1]), np.log(d[-3:, 7]), 1)[0] if len(d) >= 3 else np.nan
        axes[0].loglog(d[:, 1], d[:, 7], st, color=col, mfc=SURF if "--" in st else col, label=f"{lab} (pente {pente:.2f})")
    N = b["couple"][:, 1]
    axes[0].loglog(N, b["couple"][-1, 7]*(N/N[-1])**1.5, ":", color=MUTED, lw=1, label=r"$N^{3/2}$")
    axes[0].loglog(N, b["CT-GMRES"][-1, 7]*(N/N[-1]), "-.", color=MUTED, lw=1, label=r"$N$")
    axes[0].set(xlabel="nombre d'inconnues N", ylabel="temps CPU par pas (s)", title="(a) coût d'un pas, Re = 1000, dt = 0.01")
    axes[0].legend(fontsize=8)
    k = np.argmin(abs(b["couple"][:, 0] - 64))
    parts = ["assemblage", "étape 1 / système couplé", "étape 2", "étape 3"]
    cols = [MUTED, BLEU, VERT, "#0e3d7e"]
    for i, m in enumerate(("CT-LU", "CT-GMRES", "couple")):
        g = 0
        for j, (pt, c) in enumerate(zip(parts, cols)):
            v = b[m][k, 3 + j]
            axes[1].barh(i, v, left=g, color=c, height=0.6, edgecolor=SURF, lw=2, label=pt if i == 0 else None)
            g += v
        axes[1].text(g, i, f"  {g:.3f} s", va="center", fontsize=9, color=INK2)
    axes[1].set_yticks(range(3), [noms[m][0] for m in ("CT-LU", "CT-GMRES", "couple")])
    axes[1].set(xlabel="temps CPU par pas (s)", title=f"(b) répartition, n = {int(b['couple'][k, 0])}")
    axes[1].legend(fontsize=8, loc="lower right")
    axes[1].grid(axis="y", visible=False)
    if avecmms:
        for c, m, lab, col, st in [(ft[0], "CT-LU", "CT", BLEU, "o-"), (ft[1], "couple", "couplé", ORANGE, "s--")]:
            d = np.loadtxt(c)
            axes[2].loglog(d[:, 1]*b[m][k64[0], 7], d[:, 2], st, color=col, mfc=SURF if "--" in st else col, label=lab)
        axes[2].set(xlabel="temps CPU estimé (s)", ylabel=r"$\|u - u_h\|$ à T = 1",
                    title="(c) précision et coût (solution manufacturée, n = 64)")
        axes[2].legend()
    enregistrer(fig, "p3_couts")
    lig = ["\\begin{tabular}{lccc}", "\\toprule", "méthode & exposant (temps $\\sim N^\\alpha$) & temps par pas, $n = 64$ & $n = 128$ \\\\", "\\midrule"]
    for m in ("CT-LU", "CT-GMRES", "couple"):
        d = b[m]
        a = np.polyfit(np.log(d[-3:, 1]), np.log(d[-3:, 7]), 1)[0]
        t64 = d[d[:, 0] == 64, 7]
        t128 = d[d[:, 0] == 128, 7]
        f = lambda v: f"{v[0]:.3f}".replace(".", "{,}") + " s" if len(v) else "--"
        lig.append(f"{noms[m][0]} & {a:.2f}".replace(".", "{,}") + f" & {f(t64)} & {f(t128)} \\\\")
    table("complexite", lig + ["\\bottomrule", "\\end{tabular}"])


def p3q4():
    f = sorted([c for c in os.listdir(f"{RES}/bench") if c.startswith("tailles_n")], key=lambda c: int(c[9:-4])) \
        if os.path.isdir(f"{RES}/bench") else []
    if not f:
        return print("  (sauté : lancer make bench)")
    t = [c for c in f if c == "tailles_n64.txt"] or f[-1:]
    n, Nu, Np, nA, nL, nM, nK = np.loadtxt(f"{RES}/bench/{t[0]}")
    sep = lambda v: f"{int(v):,}".replace(",", "\\,")
    lig = ["\\begin{tabular}{llccl}", "\\toprule", f"système ($n = {int(n)}$) & inconnues & nnz & propriétés & solveur \\\\", "\\midrule",
           f"CT 1 : $A(u^n)$ & {sep(Nu)} ($\\times 2$) & {sep(nA)} & non symétrique, coercive & GMRES--Jacobi ou LU \\\\",
           f"CT 2 : $L$ & {sep(Np)} & {sep(nL)} & symétrique positive & LU factorisée une fois \\\\",
           f"CT 3 : $M$ & {sep(Nu)} ($\\times 2$) & {sep(nM)} & symétrique définie positive & LU factorisée une fois \\\\",
           f"couplé : $K(u^n)$ & {sep(2*Nu + Np)} & {sep(nK)} & non symétrique, indéfinie & LU à chaque pas \\\\",
           "\\bottomrule", "\\end{tabular}"]
    table("systemes", lig)


def p3q9():
    c = f"{RES}/solveurs/iterations.txt"
    if not os.path.exists(c):
        return print("  (sauté : make solveurs, facultatif)")
    d = np.atleast_2d(np.loadtxt(c))
    cas = sorted({(v[1], v[2]) for v in d}, key=lambda v: (-v[0], -v[1]))
    ns = sorted({int(v[0]) for v in d})
    lig = ["\\begin{tabular}{l" + "c"*len(ns) + "}", "\\toprule",
           "produits matrice--vecteur & " + " & ".join(f"$n = {k}$" for k in ns) + " \\\\", "\\midrule"]
    for nu, dt in cas:
        val = [int(v[3]) for k in ns for v in d if v[0] == k and v[1] == nu and v[2] == dt]
        lig.append(f"$\\nu = {nu:g}$, $\\Delta t = {dt:g}$ & ".replace(".", "{,}") + " & ".join(map(str, val)) + " \\\\")
    table("solveurs", lig + ["\\bottomrule", "\\end{tabular}"])


if __name__ == "__main__":
    toutes = {"q1": q1, "q2": q2, "q3": q3, "q4": q4, "q5": q5, "q6": q6,
              "p3q3": p3q3, "p3profils": p3_profils, "p3q4": p3q4, "p3q5": p3q5, "p3q6": p3q6, "p3q7": p3q7, "p3q8": p3q8, "p3q9": p3q9}
    for q in sys.argv[1:] or toutes:
        print(q)
        toutes[q]()
