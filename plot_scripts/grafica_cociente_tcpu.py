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

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(x, ratio, yerr=error, marker="o", capsize=4,
                linewidth=2, label=r"$\overline{t}_{CPU,G}/\overline{t}_{CPU,NF}$")
    ax.plot(x, iter_ratio, marker="s", linestyle="--", linewidth=1.8,
            label=r"$\overline{N}_{G}/\overline{N}_{NF}$")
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
