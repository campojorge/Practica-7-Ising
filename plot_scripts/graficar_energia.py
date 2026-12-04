from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# 1. Rutas de los archivos generados por C
ruta_nfold = "../data_results/energia_N-FW_N=64_J=0.000000_H=0.300000_kBT=2.500000.csv"
ruta_glauber = "../data_results/energia_N=64_J=0.000000_H=0.300000_kBT=2.500000.csv"

# Carpeta donde se guardará la imagen
carpeta_salida = Path("../plot_results")
carpeta_salida.mkdir(parents=True, exist_ok=True)

# 2. Función para cargar y promediar un archivo CSV
def procesar_csv(ruta: str) -> pd.DataFrame:
    # Leemos ignorando la línea de comentario y separando por espacios
    df = pd.read_csv(
        ruta,
        sep=r"\s+",
        comment="#",
        names=["simulacion", "MCSS", "U"],
        encoding="latin-1"
    )

    # Redondeamos MCSS para evitar errores de precisión al agrupar
    df["MCSS"] = df["MCSS"].round(10)

    # Calculamos media y error estándar (SEM)
    resumen = df.groupby("MCSS")["U"].agg(
        U_media="mean",
        U_sem="sem"
    ).reset_index()

    return resumen


# Procesamos ambos conjuntos de datos
datos_nfold = procesar_csv(ruta_nfold)
datos_glauber = procesar_csv(ruta_glauber)

# 3. Curva teórica exacta para J = 0, H > 0,
# configuración inicial tablero de ajedrez (U(0) = 0)
H = 0.3
kBT = 2.5
t_teorico = np.linspace(0, 10.0, 300)

# Energía media por espín: U(t)/N = -H * tanh(H/kBT) * (1 - exp(-t))
# Si energy() devuelve la energía total, se utiliza el factor N.
N = 64
es_energia_total = abs(datos_nfold["U_media"].iloc[-1]) > 1.0
factor = N if es_energia_total else 1.0
U_teorica = -factor * H * np.tanh(H / kBT) * (1.0 - np.exp(-t_teorico))

# 4. Representación gráfica
fig, ax = plt.subplots(figsize=(8, 5), dpi=120)

# Curva teórica de referencia
ax.plot(
    t_teorico, U_teorica,
    color="black", linestyle="-", linewidth=1.5,
    label="Solución analítica exacta"
)

# Datos de Glauber estándar
ax.errorbar(
    datos_glauber["MCSS"], datos_glauber["U_media"],
    yerr=datos_glauber["U_sem"],
    fmt="o", markersize=5, markerfacecolor="none", markeredgecolor="tab:blue",
    ecolor="tab:blue", elinewidth=1, capsize=2, alpha=0.85,
    label="Glauber estándar"
)

# Datos de n-fold way
ax.errorbar(
    datos_nfold["MCSS"], datos_nfold["U_media"],
    yerr=datos_nfold["U_sem"],
    fmt="x", markersize=5, color="tab:red",
    ecolor="tab:red", elinewidth=1, capsize=2, alpha=0.85,
    label="n-fold way (BKL)"
)

ax.set_title(
    "Relajación de la energía media: Glauber vs n-fold way\n"
    "($L=8$, $J=0$, $H=0.3$, $k_B T=2.5$, $10\\,000$ simulaciones)"
)
ax.set_xlabel("Tiempo (MCSS)")
ax.set_ylabel("Energía media $\\langle U \\rangle$")
ax.grid(True, linestyle="--", alpha=0.4)
ax.set_xscale("log")
ax.legend()

plt.tight_layout()

# 5. Guardar la imagen en plot_results
nombre_imagen = (
    f"energia_Glauber_vs_nfold_N={N}_H={H:.6f}"
    f"_kBT={kBT:.6f}_log.png"
)
ruta_imagen = carpeta_salida / nombre_imagen

fig.savefig(ruta_imagen, dpi=300, bbox_inches="tight")
print(f"Imagen guardada en: {ruta_imagen.resolve()}")

