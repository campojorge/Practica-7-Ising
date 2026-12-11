import re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# 1. Lista con las temperaturas a representar
temperaturas = [
    "0.100000",
    "1.361511",
    "1.815348",
    "2.100000",
    "2.500000"
]

# Parámetros base de la ruta
N_str = "64"
J_str = "0.000000"
H_str = "0.300000"

# Paleta de colores para cada temperatura
colores = [
    "tab:blue",
    "tab:orange",
    "tab:green",
    "tab:red",
    "tab:purple"
]

# Carpeta donde se guardará la imagen
carpeta_salida = Path("../plot_results")
carpeta_salida.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. FUNCIONES AUXILIARES
# ============================================================

def extraer_parametros(ruta: str) -> dict:

    patron = (
        r"N=(\d+)_J=([-+]?\d*\.?\d+)"
        r"_H=([-+]?\d*\.?\d+)_kBT=([-+]?\d*\.?\d+)"
    )

    coincidencia = re.search(patron, ruta)

    if not coincidencia:
        raise ValueError(
            f"No se pudieron extraer los parámetros de: {ruta}"
        )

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

    return (
        df.groupby("MCSS")["U"]
        .agg(U_media="mean", U_sem="sem")
        .reset_index()
    )


# ============================================================
# 3. CONFIGURACIÓN DE LA FIGURA
# ============================================================

fig, ax = plt.subplots(figsize=(10, 6), dpi=120)

t_teorico = np.linspace(0, 10.0, 300)

leyenda_temperaturas = []

for kBT_str, color in zip(temperaturas, colores):

    ruta_mc_clasico = (
        f"../data_results/energia_N={N_str}_J={J_str}"
        f"_H={H_str}_kBT={kBT_str}.csv"
    )

    ruta_nfold = (
        f"../data_results/energia_N-FW_N={N_str}_J={J_str}"
        f"_H={H_str}_kBT={kBT_str}.csv"
    )

    params = extraer_parametros(ruta_mc_clasico)

    N, L, J, H, kBT = (
        params["N"],
        params["L"],
        params["J"],
        params["H"],
        params["kBT"]
    )

    datos_mc_clasico = procesar_csv(ruta_mc_clasico)
    datos_nfold = procesar_csv(ruta_nfold)

    # Curva teórica exacta
    es_energia_total = abs(datos_nfold["U_media"].iloc[-1]) > 1.0

    factor = N if es_energia_total else 1.0

    U_teorica = (
        -factor * H * np.tanh(H / kBT)
        * (1.0 - np.exp(-t_teorico))
    )

    # --------------------------------------------------------
    # 1) Solución analítica exacta (línea continua)
    # --------------------------------------------------------

    ax.plot(
        t_teorico,
        U_teorica,
        color=color,
        linestyle="-",
        linewidth=1.8,
        alpha=0.9
    )

    # --------------------------------------------------------
    # 2) MonteCarlo Clásico (círculos)
    # --------------------------------------------------------

    ax.errorbar(
        datos_mc_clasico["MCSS"],
        datos_mc_clasico["U_media"],
        yerr=datos_mc_clasico["U_sem"],
        fmt="o",
        markersize=4.5,
        markerfacecolor="none",
        markeredgecolor=color,
        ecolor=color,
        elinewidth=1,
        capsize=2,
        alpha=0.8
    )

    # --------------------------------------------------------
    # 3) n-fold way (cruces)
    # --------------------------------------------------------

    ax.errorbar(
        datos_nfold["MCSS"],
        datos_nfold["U_media"],
        yerr=datos_nfold["U_sem"],
        fmt="x",
        markersize=4.5,
        color=color,
        ecolor=color,
        elinewidth=1,
        capsize=2,
        alpha=0.8
    )

    # Entrada para la leyenda de temperaturas
    leyenda_temperaturas.append(
        Line2D(
            [0], [0],
            color=color,
            lw=2,
            label=f"$k_B T = {kBT:g}$"
        )
    )


# ============================================================
# 4. DOBLE LEYENDA: TEMPERATURAS Y MÉTODOS
# ============================================================

leyenda_metodos = [

    Line2D(
        [0], [0],
        color="black",
        lw=1.8,
        linestyle="-",
        label="Solución analítica exacta"
    ),

    Line2D(
        [0], [0],
        color="black",
        marker="o",
        markerfacecolor="none",
        linestyle="None",
        markersize=5,
        label="MonteCarlo Clásico"
    ),

    Line2D(
        [0], [0],
        color="black",
        marker="x",
        linestyle="None",
        markersize=5,
        label="n-fold way (BKL)"
    ),
]

leg1 = ax.legend(
    handles=leyenda_temperaturas,
    title="Temperatura",
    loc="upper right",
    frameon=True,
    fontsize=9.5
)

ax.add_artist(leg1)

ax.legend(
    handles=leyenda_metodos,
    title="Método",
    loc="center right",
    frameon=True,
    fontsize=9.5
)


# ============================================================
# 5. TÍTULOS Y EJES
# ============================================================

ax.set_title(
    "Relajación de la energía media a distintas temperaturas: "
    "MonteCarlo Clásico vs n-fold way\n"
    f"($L={L}$, $J={J:g}$, $H={H:g}$, $10\\,000$ simulaciones)",
    fontsize=12.5
)

ax.set_xlabel(
    "Tiempo (MCSS)",
    fontsize=11
)

ax.set_ylabel(
    r"Energía media $\langle U \rangle$",
    fontsize=11
)

ax.grid(
    True,
    linestyle="--",
    alpha=0.4
)

plt.tight_layout()


# ============================================================
# 6. GUARDAR LA IMAGEN EN PLOT_RESULTS
# ============================================================

nombre_imagen = (
    f"comparacion_{len(temperaturas)}_temperaturas_juntas.png"
)

ruta_imagen = carpeta_salida / nombre_imagen

fig.savefig(
    ruta_imagen,
    dpi=300,
    bbox_inches="tight"
)

print(f"Imagen guardada en: {ruta_imagen.resolve()}")

