import numpy as np
import matplotlib.pyplot as plt
from analisis_comun import collect_summary, save_summary_csv, finish_figure

def main():
    data = collect_summary()
    save_summary_csv(data)

    x = np.array([r["T_Tc"] for r in data], dtype=float)
    y = np.array([r["cpu_ratio"] for r in data], dtype=float)
    sy = np.array([r["cpu_ratio_sem"] for r in data], dtype=float)

    if np.any(y <= 0):
        raise ValueError("El ajuste exponencial requiere cocientes positivos.")

    # Ajuste lineal de ln(R) = ln(A) + B*x.
    # Si hay incertidumbres válidas, se usan como pesos aproximados
    # en el espacio logarítmico.
    log_y = np.log(y)
    valid = np.isfinite(sy) & (sy > 0)
    if np.count_nonzero(valid) >= 2:
        sigma_log = sy[valid] / y[valid]
        coeff = np.polyfit(x[valid], log_y[valid], 1, w=1.0/sigma_log)
        fit_label = "Ajuste ponderado"
    else:
        coeff = np.polyfit(x, log_y, 1)
        fit_label = "Ajuste no ponderado"

    B, log_A = coeff
    A = np.exp(log_A)
    y_fit = A * np.exp(B * x)

    # R² calculado en el espacio logarítmico, donde el modelo es lineal.
    residuals = log_y - (log_A + B*x)
    ss_res = np.sum(residuals**2)
    ss_tot = np.sum((log_y - np.mean(log_y))**2)
    r2_log = 1.0 - ss_res/ss_tot if ss_tot > 0 else np.nan

    print("\nAjuste exponencial del cociente de tiempos:")
    print(f"R(T/Tc) = A exp(B T/Tc)")
    print(f"A = {A:.8g}")
    print(f"B = {B:.8g}")
    print(f"R² en escala logarítmica = {r2_log:.6f}")
    print(f"Tipo de ajuste: {fit_label}")

    x_dense = np.linspace(np.min(x), np.max(x), 400)
    y_dense = A * np.exp(B*x_dense)

    # Figura 1: datos y exponencial en escala lineal.
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(x, y, yerr=sy, fmt="o", capsize=4,
                markersize=6, label="Datos")
    ax.plot(x_dense, y_dense, linewidth=2.2,
            label=rf"$R(x)={A:.3g}e^{{{B:.3g}x}}$")
    ax.set_xlabel(r"$T/T_c$", fontsize=13)
    ax.set_ylabel(r"$t_{CPU,G}/t_{CPU,NF}$", fontsize=13)
    ax.set_title("Ajuste exponencial del cociente de tiempos de CPU", fontsize=14)
    ax.grid(True, alpha=0.3)
    ax.legend(title=rf"$R^2_{{\ln R}}={r2_log:.4f}$")
    fig.tight_layout()
    finish_figure(fig, "grafica_ajuste_exponencial_tcpu.png")

    # Figura 2: diagnóstico semilogarítmico.
    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(x, y, yerr=sy, fmt="o", capsize=4,
                markersize=6, label="Datos")
    ax.plot(x_dense, y_dense, linewidth=2.2, label="Exponencial ajustada")
    ax.set_yscale("log")
    ax.set_xlabel(r"$T/T_c$", fontsize=13)
    ax.set_ylabel(r"$t_{CPU,G}/t_{CPU,NF}$ (escala logarítmica)", fontsize=13)
    ax.set_title("Comprobación del carácter exponencial", fontsize=14)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    finish_figure(fig, "grafica_comprobacion_exponencial_semilog.png")

if __name__ == "__main__":
    main()
