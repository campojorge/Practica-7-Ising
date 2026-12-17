import numpy as np
import matplotlib.pyplot as plt
from analisis_comun import collect_summary, save_summary_csv, finish_figure

def main():
    data = collect_summary()
    save_summary_csv(data)

    x = np.array([r["T_Tc"] for r in data])
    g = np.array([r["iter_G"] for r in data])
    ge = np.array([r["iter_G_sem"] for r in data])
    nf = np.array([r["iter_NF"] for r in data])
    nfe = np.array([r["iter_NF_sem"] for r in data])

    # Resta (iteraciones ahorradas) y propagación de error en cuadratura
    diff = g - nf
    diff_err = np.sqrt(ge**2 + nfe**2)

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(x, diff, yerr=diff_err, marker="o", capsize=4,
                linewidth=2, color="tab:green",
                label="Glauber − N-Fold Way")

    ax.set_xlabel(r"$T/T_c$", fontsize=13)
    ax.set_ylabel("Diferencia de iteraciones (Glauber − N-Fold Way)", fontsize=13)
    ax.set_title("Iteraciones ahorradas por el algoritmo N-Fold Way", fontsize=15)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    finish_figure(fig, "grafica_diferencia_iteraciones.png")

if __name__ == "__main__":
    main()