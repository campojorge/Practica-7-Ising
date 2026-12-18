import numpy as np
import matplotlib.pyplot as plt
from analisis_comun import collect_summary, save_summary_csv, finish_figure

def main():
    data = collect_summary()
    save_summary_csv(data)

    x = np.array([r["T_Tc"] for r in data])
    ratio = np.array([r["cpu_ratio"] for r in data])
    error = np.array([r["cpu_ratio_sem"] for r in data])
    iter_ratio = np.array([r["iter_ratio"] for r in data])
    g = np.array([r["iter_G"] for r in data])
    ge = np.array([r["iter_G_sem"] for r in data])
    nf = np.array([r["iter_NF"] for r in data])
    nfe = np.array([r["iter_NF_sem"] for r in data])
    iter_error = iter_ratio * np.sqrt((ge / g)**2 + (nfe / nf)**2)

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(x, ratio, yerr=error, fmt='o',capsize=4, label=r"$\overline{t}_{CPU,G}/\overline{t}_{CPU,NF}$")
    ax.errorbar(x, iter_ratio, yerr=iter_error,fmt='s', capsize=4, elinewidth=1.5,label=r"$\overline{N}_{G}/\overline{N}_{NF}$")
    ax.axhline(1, color="gray", linestyle=":", linewidth=1)
    ax.set_xlabel(r"$T/T_c$", fontsize=13)
    ax.set_ylabel("Cociente", fontsize=13)
    ax.set_title("Cociente de tiempos de CPU y de iteraciones", fontsize=15)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    finish_figure(fig, "grafica_cociente_tcpu.png")

if __name__ == "__main__":
    main()