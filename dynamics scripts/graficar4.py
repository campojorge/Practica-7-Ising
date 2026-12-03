import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# 1. Lista con las 5 temperaturas a representar (ajusta los decimales a tus nombres de archivo)
temperaturas = ["0.100000", "1.361511", "1.815348", "2.100000", "2.500000"]  # <-- Cambia aquí las cinco temperaturas que hayas simulado

# Parámetros base de la ruta
N_str = "64"
J_str = "0.000000"
H_str = "0.300000"

# Paleta de 5 colores bien diferenciados para cada temperatura
colores = ["tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple"]

# 2. Funciones auxiliares
def extraer_parametros(ruta: str) -> dict:
    patron = r"N=(\d+)_J=([-+]?\d*\.?\d+)_H=([-+]?\d*\.?\d+)_kBT=([-+]?\d*\.?\d+)"
    coincidencia = re.search(patron, ruta)
    if not coincidencia:
        raise ValueError(f"No se pudieron extraer los parámetros de: {ruta}")
    N = int(coincidencia.group(1))
    return {
        "N": N,
        "L": int(round(np.sqrt(N))),
        "J": float(coincidencia.group(2)),
        "H": float(coincidencia.group(3)),
        "kBT": float(coincidencia.group(4)),
    }

def procesar_csv(ruta: str) -> pd.DataFrame:
    df = pd.read_csv(
        ruta,
        sep=r"\s+",
        comment="#",
        names=["simulacion", "MCSS", "U"],
        encoding="latin-1"
    )
    df["MCSS"] = df["MCSS"].round(10)
    return df.groupby("MCSS")["U"].agg(U_media="mean", U_sem="sem").reset_index()

# 3. Configuración de la figura única
fig, ax = plt.subplots(figsize=(10, 6), dpi=120)
t_teorico = np.linspace(0, 10.0, 300)

leyenda_temperaturas = []

for kBT_str, color in zip(temperaturas, colores):
    ruta_glauber = f"../data_results/energia_N={N_str}_J={J_str}_H={H_str}_kBT={kBT_str}.csv"
    ruta_nfold   = f"../data_results/energia_N-FW_N={N_str}_J={J_str}_H={H_str}_kBT={kBT_str}.csv"

    params = extraer_parametros(ruta_glauber)
    N, L, J, H, kBT = params["N"], params["L"], params["J"], params["H"], params["kBT"]

    datos_glauber = procesar_csv(ruta_glauber)
    datos_nfold   = procesar_csv(ruta_nfold)

    # Curva teórica exacta
    es_energia_total = abs(datos_nfold["U_media"].iloc[-1]) > 1.0
    factor = N if es_energia_total else 1.0
    U_teorica = -factor * H * np.tanh(H / kBT) * (1.0 - np.exp(-t_teorico))

    # 1) Solución analítica exacta (línea continua)
    ax.plot(
        t_teorico, U_teorica,
        color=color, linestyle="-", linewidth=1.8, alpha=0.9
    )

    # 2) Glauber estándar (círculos)
    ax.errorbar(
        datos_glauber["MCSS"], datos_glauber["U_media"],
        yerr=datos_glauber["U_sem"],
        fmt="o", markersize=4.5, markerfacecolor="none", markeredgecolor=color,
        ecolor=color, elinewidth=1, capsize=2, alpha=0.8
    )

    # 3) n-fold way (cruces)
    ax.errorbar(
        datos_nfold["MCSS"], datos_nfold["U_media"],
        yerr=datos_nfold["U_sem"],
        fmt="x", markersize=4.5, color=color,
        ecolor=color, elinewidth=1, capsize=2, alpha=0.8
    )

    # Entrada limpia para la leyenda de colores (temperaturas)
    leyenda_temperaturas.append(
        Line2D([0], [0], color=color, lw=2, label=f"$k_B T = {kBT:g}$")
    )

# 4. Doble leyenda: una para los colores (temperaturas) y otra para los símbolos (métodos)
leyenda_metodos = [
    Line2D([0], [0], color="black", lw=1.8, linestyle="-", label="Solución analítica exacta"),
    Line2D([0], [0], color="black", marker="o", markerfacecolor="none", linestyle="None", markersize=5, label="Glauber estándar"),
    Line2D([0], [0], color="black", marker="x", linestyle="None", markersize=5, label="n-fold way (BKL)"),
]

leg1 = ax.legend(handles=leyenda_temperaturas, title="Temperatura", loc="upper right", frameon=True, fontsize=9.5)
ax.add_artist(leg1)
ax.legend(handles=leyenda_metodos, title="Método", loc="center right", frameon=True, fontsize=9.5)

# 5. Títulos y ejes
ax.set_title(
    f"Relajación de la energía media a distintas temperaturas: Glauber vs n-fold way\n"
    f"($L={L}$, $J={J:g}$, $H={H:g}$, $10\\,000$ simulaciones)",
    fontsize=12.5
)
ax.set_xlabel("Tiempo (MCSS)", fontsize=11)
ax.set_ylabel("Energía media $\\langle U \\rangle$", fontsize=11)
ax.grid(True, linestyle="--", alpha=0.4)

plt.tight_layout()
plt.savefig("../data_results/comparacion_4_temperaturas_juntas.png", dpi=300)
plt.show()