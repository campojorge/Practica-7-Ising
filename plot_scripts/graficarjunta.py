from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# 1. Parámetros físicos comunes y las dos temperaturas a comparar
N = 64
L = 8
J = 0.0
H = 0.3
temperaturas = [1.361511, 1.815348]  # Cambia aquí las dos temperaturas

# Colores distintos para cada temperatura
colores = ["tab:blue", "tab:red"]

# Carpeta donde se guardará la imagen
carpeta_salida = Path("../plot_results")
carpeta_salida.mkdir(parents=True, exist_ok=True)

# 2. Función para cargar y promediar un archivo CSV sobre todas las simulaciones
def procesar_csv(ruta: str) -> pd.DataFrame:
    df = pd.read_csv(
        ruta,
        sep=r"\s+",
        comment="#",
        names=["simulacion", "MCSS", "U"],
        encoding="latin-1"
    )
    df["MCSS"] = df["MCSS"].round(10)
    resumen = df.groupby("MCSS")["U"].agg(
        U_media="mean",
        U_sem="sem"
    ).reset_index()
    return resumen

# 3. Configuración de la figura
fig, ax = plt.subplots(figsize=(9, 5.5), dpi=120)
t_teorico = np.linspace(0, 10.0, 300)

for kBT, color in zip(temperaturas, colores):
    # Rutas automáticas según el formato de salida de tus códigos en C
    # (Revisa si tus archivos llevan tilde en "energía" o "int" en n-fold)
    ruta_glauber = f"../data_results/energia_N={N}_J={J:.6f}_H={H:.6f}_kBT={kBT:.6f}.csv"
    ruta_nfold = f"../data_results/energia_N-FW_N={N}_J={J:.6f}_H={H:.6f}_kBT={kBT:.6f}.csv"

    datos_glauber = procesar_csv(ruta_glauber)
    datos_nfold = procesar_csv(ruta_nfold)

    # Curva teórica exacta para esta temperatura
    es_energia_total = abs(datos_nfold["U_media"].iloc[-1]) > 1.0
    factor = N if es_energia_total else 1.0
    U_teorica = -factor * H * np.tanh(H / kBT) * (1.0 - np.exp(-t_teorico))

    # 1) Solución analítica exacta
    ax.plot(
        t_teorico, U_teorica,
        color=color, linestyle="-", linewidth=1.8, alpha=0.9,
        label=f"Teórica ($k_B T = {kBT}$)"
    )

    # 2) Glauber estándar (círculos)
    ax.errorbar(
        datos_glauber["MCSS"], datos_glauber["U_media"],
        yerr=datos_glauber["U_sem"],
        fmt="o", markersize=5, markerfacecolor="none", markeredgecolor=color,
        ecolor=color, elinewidth=1, capsize=2, alpha=0.8,
        label=f"Glauber ($k_B T = {kBT}$)"
    )

    # 3) n-fold way (cruces)
    ax.errorbar(
        datos_nfold["MCSS"], datos_nfold["U_media"],
        yerr=datos_nfold["U_sem"],
        fmt="x", markersize=5, color=color,
        ecolor=color, elinewidth=1, capsize=2, alpha=0.8,
        label=f"n-fold way ($k_B T = {kBT}$)"
    )

# 4. Formato y leyenda
ax.set_title(
    f"Relajación de la energía media: Glauber vs n-fold way\n"
    f"($L={L}$, $J={J}$, $H={H}$, $10\\,000$ simulaciones)"
)
ax.set_xlabel("Tiempo (MCSS)")
ax.set_ylabel("Energía media $\\langle U \\rangle$")
ax.grid(True, linestyle="--", alpha=0.4)
ax.legend(ncol=2, fontsize=9, frameon=True)

plt.tight_layout()

# 5. Guardar la imagen en plot_results
temperaturas_nombre = "_".join(f"{T:.6f}" for T in temperaturas)
nombre_imagen = (
    f"energia_Glauber_vs_nfold_N={N}_J={J:.6f}_H={H:.6f}"
    f"_kBT={temperaturas_nombre}.png"
)
ruta_imagen = carpeta_salida / nombre_imagen

fig.savefig(ruta_imagen, dpi=300, bbox_inches="tight")
print(f"Imagen guardada en: {ruta_imagen.resolve()}")

