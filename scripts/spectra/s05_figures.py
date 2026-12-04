"""A-37 step 5: figures drawn only from the CSV outputs of s04 (per_entry.csv, b2_sse_curve.csv, shift_function.csv).
Run: .venv/bin/python -I scripts/spectra/s05_figures.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "results", "revision", "spectra")
FIG = os.path.join(OUT, "figures")
PC2 = (1.0652212532491088, 1.122468498416969, 1.227989879104256)
COL = {"P_L": "#2b6cb0", "placebo": "#c05621"}


def main():
    os.makedirs(FIG, exist_ok=True)
    P = pd.read_csv(os.path.join(OUT, "per_entry.csv"))
    L, PL = P[P["pop"] == "P_L"], P[P["pop"] == "placebo"]

    # 1. f-sum
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    bins = np.linspace(0.85, 1.15, 61)
    for name, D in (("P_L", L), ("placebo", PL)):
        ax[0].hist(np.clip(np.exp(D["lnR"]), bins[0], bins[-1]), bins=bins, alpha=0.6, color=COL[name],
                   label=f"{name} (n={len(D)})", density=True)
    ax[0].axvline(1, color="k", lw=0.8)
    ax[0].set_xlabel(r"$R=\int\omega\varepsilon_2^{\rm MBJ}d\omega\,/\int\omega\varepsilon_2^{\rm OPT}d\omega$")
    ax[0].set_ylabel("density")
    ax[0].legend(frameon=False, fontsize=8)
    for name, D in (("P_L", L), ("placebo", PL)):
        ax[1].scatter(D["nat"], D["S_PAW_O"], s=10, alpha=0.6, color=COL[name], label=name)
        ax[1].scatter(D["nat"], D["S_A_O"], s=10, alpha=0.6, marker="x", color=COL[name])
    ax[1].axhline(1, color="k", lw=0.8)
    ax[1].set_xlabel("atoms per cell")
    ax[1].set_ylabel(r"$F_{\rm OPT}/[(\pi/2)(\hbar\omega_p)^2]$  (o PAW NELECT, x conv. A)")
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_a37a_fsum.png"), dpi=160)
    plt.close(fig)

    # 2. c distributions
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    bins = np.linspace(0.95, 2.2, 64)
    ax.axvspan(PC2[0], PC2[2], color="0.85", label="synthetic PC2 c10–c90")
    ax.hist(L["c_win_O"], bins=bins, histtype="step", lw=1.6, color="#2b6cb0", label=r"$c_O$, window $E_g$–30 eV")
    ax.hist(L["c_full_O"], bins=bins, histtype="step", lw=1.6, color="#2f855a", label=r"$c_O$, full grid")
    ax.hist(L["c_real_L2"], bins=bins, histtype="step", lw=1.6, color="#9b2c2c", ls="--",
            label=r"$c_{\rm real}$ (exact L2 shift / 2u)")
    ax.set_xlabel("c")
    ax.set_ylabel("entries (P_L)")
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_a37b_c.png"), dpi=160)
    plt.close(fig)

    # 3. exponent
    sse = pd.read_csv(os.path.join(OUT, "b2_sse_curve.csv"))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    x = L["c_win_O"] * L["u"]
    ax[0].scatter(x, L["y"], s=8, alpha=0.6, color="#2b6cb0")
    xx = np.linspace(0, x.max() * 1.05, 10)
    pc = float(np.sum(x * L["y"]) / np.sum(x * x))
    for k, ls in ((1, ":"), (2, "--"), (3, "-.")):
        ax[0].plot(xx, k * xx, ls, color="0.4", lw=0.9, label=f"L{k}: p={k}")
    ax[0].plot(xx, pc * xx, color="#c53030", lw=1.4, label=f"OLS through origin p={pc:.2f}")
    ax[0].set_xlabel(r"$c_O\,u$")
    ax[0].set_ylabel(r"$y=\ln[(\bar\varepsilon_O-1)/(\bar\varepsilon_M-1)]$")
    ax[0].legend(frameon=False, fontsize=7)
    s = sse["SSE"] / sse["SSE"].min()
    ax[1].plot(sse["p"], s, color="#2b6cb0")
    ps = float(sse["p"][sse["SSE"].idxmin()])
    ax[1].axvline(ps, color="#c53030", lw=1, label=f"p* = {ps:.2f}")
    for k in (1, 2, 3):
        ax[1].axvline(k, color="0.6", lw=0.7, ls=":")
    ax[1].set_ylim(0.9, min(6, s.max()))
    ax[1].set_xlabel("p in exact rigid shift of each OPT spectrum")
    ax[1].set_ylabel("SSE / min SSE")
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_a37b_exponent.png"), dpi=160)
    plt.close(fig)

    # 4. decomposition
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for name, D in (("P_L", L), ("placebo", PL)):
        ax[0].scatter(D["y_spec"], D["y_E"], s=10, alpha=0.6, color=COL[name], label=f"{name}: transition-energy term")
        ax[0].scatter(D["y_spec"], D["y_F"], s=10, alpha=0.6, marker="x", color=COL[name],
                      label=f"{name}: oscillator-strength term")
    lim = [min(0, P["y_spec"].min()), P["y_spec"].max() * 1.05]
    ax[0].plot(lim, lim, color="k", lw=0.7)
    ax[0].axhline(0, color="0.5", lw=0.5)
    ax[0].set_xlabel(r"$y_{\rm spec}$")
    ax[0].set_ylabel("term")
    ax[0].legend(frameon=False, fontsize=7)
    names = ["P_L", "placebo"]
    yE = [L["y_E"].mean(), PL["y_E"].mean()]
    yF = [L["y_F"].mean(), PL["y_F"].mean()]
    ax[1].bar(names, yE, color="#2b6cb0", label=r"mean $\ln(\langle E^{-2}\rangle_O/\langle E^{-2}\rangle_M)$")
    ax[1].bar(names, yF, bottom=[min(0, v) if f < 0 else v for v, f in zip(yE, yF)], color="#dd6b20",
              label=r"mean $\ln(F_O/F_M)$")
    ax[1].axhline(0, color="k", lw=0.6)
    ax[1].set_ylabel("contribution to mean y_spec")
    ax[1].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_a37c_decomposition.png"), dpi=160)
    plt.close(fig)

    # 5. placebo shift function
    sf = pd.read_csv(os.path.join(OUT, "shift_function.csv"))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    for name in ("P_L", "placebo"):
        d = sf[sf["pop"] == name]
        ax[0].errorbar(d["q"], d["median_dE"], yerr=[d["median_dE"] - d["ci_lo"], d["ci_hi"] - d["median_dE"]],
                       marker="o", capsize=3, color=COL[name], label=f"{name}: median ΔE_q")
        md = float(P.loc[P["pop"] == name, "Delta"].median())
        ax[0].axhline(md, color=COL[name], ls=":", lw=1, label=f"{name}: median gap change Δ = {md:.2f} eV")
    ax[0].set_xlabel("quantile q of the ε−1 weight ε₂/ω")
    ax[0].set_ylabel(r"$E_q^{\rm MBJ}-E_q^{\rm OPT}$ (eV)")
    ax[0].legend(frameon=False, fontsize=7)
    regs = ["edge", "mid", "high"]
    w = 0.38
    for i, (name, D) in enumerate((("P_L", L), ("placebo", PL))):
        sh = [D[f"dI_{r}"].mean() / D["dI_total"].mean() for r in regs]
        ax[1].bar(np.arange(3) + (i - 0.5) * w, sh, width=w, color=COL[name], label=name)
    ax[1].set_xticks(range(3), [r"$E<E_g+2$", r"$E_g+2\leq E<E_g+8$", r"$E\geq E_g+8$ eV"], fontsize=8)
    ax[1].axhline(0, color="k", lw=0.6)
    ax[1].set_ylabel(r"share of $\varepsilon_O-\varepsilon_M$")
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_a37d_placebo_shift.png"), dpi=160)
    plt.close(fig)
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
