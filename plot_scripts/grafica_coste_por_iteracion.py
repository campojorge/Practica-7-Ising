import numpy as np
import matplotlib.pyplot as plt
from analisis_comun import collect_summary, save_summary_csv, finish_figure

def main():
    data = collect_summary()
    save_summary_csv(data)

    x = np.array([r["T_Tc"] for r in data])
    g = np.array([r["cost_G"] for r in data])
    ge = np.array([r["cost_G_sem"] for r in data])
    nf = np.array([r["cost_NF"] for r in data])
    nfe = np.array([r["cost_NF_sem"] for r in data])

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(x, g, yerr=ge, marker="o", capsize=4,
                linewidth=2, label="Glauber")
    ax.errorbar(x, nf, yerr=nfe, marker="s", capsize=4,
                linewidth=2, label="N-Fold Way")
    ax.set_xlabel(r"$T/T_c$", fontsize=13)
    ax.set_ylabel("Coste agregado por iteración (unidades CPU/iteración)", fontsize=12)
    ax.set_title("Coste computacional por iteración", fontsize=15)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    finish_figure(fig, "grafica_coste_por_iteracion.png")

if __name__ == "__main__":
    main()
