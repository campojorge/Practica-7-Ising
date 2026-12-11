from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

# ============================================================
# CONFIGURACIÓN
# ============================================================
BASE = Path(__file__).resolve().parent
CARPETA_DATOS = (BASE / "../data_results").resolve()
CARPETA_PLOTS = (BASE / "../plot_results").resolve()
N = 64
J = 1.0
H = -0.3
TEMPERATURAS_TEORIA = [
    1.361511,
    1.474970,
    1.588430,
    1.701889,
    1.815348,
]
TEMPERATURAS_ALTAS = [
    10,
    20,
    30,
    40,
    50,
]
# None: espacios o tabuladores.
# Usa "," si las columnas están separadas por comas.
DELIMITADOR = None
MOSTRAR_GRAFICAS = False
COLOR_MC = "tab:blue"
COLOR_NFOLD = "tab:orange"

# ============================================================
# LECTURA DE DATOS
# ============================================================
def leer_tiempos(archivo):
    datos = np.loadtxt(
        archivo,
        comments="#",
        delimiter=DELIMITADOR,
        ndmin=2,
    )
    if datos.size == 0 or datos.shape[1] != 4:
        raise ValueError(
            "Se esperan 4 columnas: "
            "simulación, iteraciones, CPU y MCSS."
        )
    if not np.all(np.isfinite(datos)):
        raise ValueError(
            "El archivo contiene valores no finitos."
        )
    if len(np.unique(datos[:, 0])) != len(datos):
        raise ValueError(
            "Hay varias filas con el mismo número de simulación."
        )
    # Cuarta columna: tiempo de primera llegada a M=0.
    tiempos = datos[:, 3]
    if np.any(tiempos < 0):
        raise ValueError(
            "Hay tiempos negativos; "
            "revisa las simulaciones incompletas."
        )
    return np.sort(tiempos)

# ============================================================
# CARGAR AMBOS MÉTODOS PARA UNA TEMPERATURA
# ============================================================
def cargar_temperatura(kBT):
    nombre = (
        f"N={N}_J={J:.6f}_H={H:.6f}_kBT={kBT:.6f}"
    )
    archivo_mc = CARPETA_DATOS / f"{nombre}.csv"
    archivo_nf = CARPETA_DATOS / f"N-FW_{nombre}.csv"
    if not archivo_mc.exists():
        print(f"No existe: {archivo_mc.name}")
        return None
    if not archivo_nf.exists():
        print(f"No existe: {archivo_nf.name}")
        return None
    try:
        tiempos_mc = leer_tiempos(archivo_mc)
        tiempos_nf = leer_tiempos(archivo_nf)
    except (ValueError, OSError) as error:
        print(f"ERROR en {nombre}: {error}")
        return None
    return nombre, tiempos_mc, tiempos_nf

# ============================================================
# DISTRIBUCIÓN ACUMULADA EMPÍRICA
# ============================================================
def fraccion_acumulada(tiempos_ordenados, tau):
    numero_llegadas = np.searchsorted(
        tiempos_ordenados,
        tau,
        side="right",
    )
    return numero_llegadas / len(tiempos_ordenados)

# ============================================================
# CONFIGURACIÓN DE LOS EJES
# ============================================================
def configurar_ejes(ax):
    # Eliminar notación científica del eje X.
    formato_x = ScalarFormatter(useOffset=False)
    formato_x.set_scientific(False)
    # Eliminar notación científica del eje Y.
    formato_y = ScalarFormatter(useOffset=False)
    formato_y.set_scientific(False)
    ax.xaxis.set_major_formatter(formato_x)
    ax.yaxis.set_major_formatter(formato_y)
    ax.set_ylim(0, 1.03)
    ax.set_yticks(
        np.linspace(0, 1, 11)
    )
    ax.tick_params(
        axis="both",
        labelsize=12,
    )
    ax.grid(
        axis="both",
        alpha=0.25,
        linewidth=0.8,
    )
    ax.set_axisbelow(True)
    ax.set_xlabel(
        r"Tiempo $\tau$ (MCSS)",
        fontsize=13,
    )
    ax.set_ylabel(
        r"Fracción que ha alcanzado $M=0$: $F(\tau)$",
        fontsize=13,
    )

# ============================================================
# FUNCIÓN GENERAL PARA REPRESENTAR LAS CDF
# ============================================================
def plot_acumulada(
    ax,
    tiempos_mc,
    tiempos_nf,
    kBT,
    mostrar_teoria=False,
):
    # --------------------------------------------------------
    # DISTRIBUCIONES ACUMULADAS EMPÍRICAS
    # --------------------------------------------------------
    # Todos los tiempos observados, ordenados y sin repetir.
    tau = np.unique(
        np.concatenate((
            [0.0],
            tiempos_mc,
            tiempos_nf,
        ))
    )
    fraccion_mc = fraccion_acumulada(
        tiempos_mc,
        tau,
    )
    fraccion_nf = fraccion_acumulada(
        tiempos_nf,
        tau,
    )
    tau_max = tau[-1]
    # --------------------------------------------------------
    # MONTE CARLO CONVENCIONAL
    # --------------------------------------------------------
    ax.step(
        tau,
        fraccion_mc,
        where="post",
        color=COLOR_MC,
        linestyle="-",
        linewidth=2.2,
        label=(
            "Monte Carlo Convencional"
            f" ({len(tiempos_mc)} simulaciones)"
        ),
    )
    # --------------------------------------------------------
    # N-FOLD WAY
    # --------------------------------------------------------
    ax.step(
        tau,
        fraccion_nf,
        where="post",
        color=COLOR_NFOLD,
        linestyle="--",
        linewidth=2.2,
        label=(
            "N-fold way"
            f" ({len(tiempos_nf)} simulaciones)"
        ),
    )
    # --------------------------------------------------------
    # EXPONENCIAL AJUSTADA
    # --------------------------------------------------------
    theta = None
    if mostrar_teoria:
        # Parámetro común ajustado a ambos métodos.
        tiempos_conjuntos = np.concatenate((
            tiempos_mc,
            tiempos_nf,
        ))
        theta = np.mean(tiempos_conjuntos)
        if theta > 0:
            tau_teoria = np.linspace(
                0,
                tau_max,
                1500,
            )
            # F(tau) = 1 - exp(-tau/theta)
            fraccion_teoria = -np.expm1(
                -tau_teoria / theta
            )
            ax.plot(
                tau_teoria,
                fraccion_teoria,
                color="black",
                linestyle=":",
                linewidth=2.8,
                label=(
                    r"Exponencial ajustada: "
                    r"$1-e^{-\tau/\theta}$"
                    + "\n"
                    + rf"$\theta={theta:.2f}$ MCSS"
                ),
            )
        else:
            print(
                "No se añade la exponencial: "
                "el tiempo medio debe ser positivo."
            )
            theta = None
    # --------------------------------------------------------
    # CONFIGURACIÓN DE LA GRÁFICA
    # --------------------------------------------------------
    configurar_ejes(ax)
    ax.set_xlim(
        0,
        tau_max if tau_max > 0 else 1,
    )
    ax.set_title(
        rf"$k_BT={kBT:g}$",
        fontsize=16,
        fontweight="bold",
    )
    ax.legend(
        loc="lower right",
        fontsize=11,
    )
    return theta

# ============================================================
# 1. DISTRIBUCIONES ACUMULADAS A BAJAS TEMPERATURAS
# ============================================================
def plot_acumuladas_bajas_temperaturas():
    if not TEMPERATURAS_TEORIA:
        print("No hay temperaturas bajas configuradas.")
        return

    ncols = 2
    nrows = (len(TEMPERATURAS_TEORIA) + ncols - 1) // ncols
    fig, ejes = plt.subplots(
        nrows,
        ncols,
        figsize=(15, 13 * nrows / 3),
        constrained_layout=True,
        squeeze=False,
    )
    ejes = ejes.flatten()
    contador_validas = 0

    for i, kBT in enumerate(TEMPERATURAS_TEORIA):
        ax = ejes[i]
        resultado = cargar_temperatura(kBT)

        if resultado is None:
            ax.text(
                0.5, 0.5,
                f"kBT = {kBT}\nDatos no disponibles",
                transform=ax.transAxes,
                ha="center",
                va="center",
                fontsize=14,
            )
            ax.set_axis_off()
            continue

        nombre, tiempos_mc, tiempos_nf = resultado

        theta = plot_acumulada(
            ax,
            tiempos_mc,
            tiempos_nf,
            kBT,
            mostrar_teoria=True,
        )
        contador_validas += 1

        if theta is not None:
            print(
                f"kBT = {kBT:.6f}: Theta del ajuste conjunto = "
                f"{theta:.6f} MCSS"
            )

    for ax in ejes[len(TEMPERATURAS_TEORIA):]:
        ax.set_visible(False)

    if contador_validas == 0:
        print("No se encontraron datos para las temperaturas bajas.")
        plt.close(fig)
        return

    fig.suptitle(
        "Comparación de distribuciones acumuladas a bajas temperaturas\n"
        rf"$N={N},\quad J={J},\quad H={H}$",
        fontsize=21,
        fontweight="bold",
    )

    salida_png = (
        CARPETA_PLOTS
        / "comparacion_acumuladas_bajas_temperaturas.png"
    )
    fig.savefig(salida_png, dpi=300, bbox_inches="tight")
    print(f"\nGráfica de bajas temperaturas guardada en: {salida_png}")

    if MOSTRAR_GRAFICAS:
        plt.show()

    plt.close(fig)



# ============================================================
# 2. COMPARACIÓN ACUMULADA A ALTAS TEMPERATURAS
# ============================================================
def plot_acumuladas_altas_temperaturas():
    fig, ejes = plt.subplots(
        3,
        2,
        figsize=(15, 13),
        constrained_layout=True,
    )
    ejes = ejes.flatten()
    contador_validas = 0
    # --------------------------------------------------------
    # REPRESENTAR LAS CINCO TEMPERATURAS
    # --------------------------------------------------------
    for i, kBT in enumerate(TEMPERATURAS_ALTAS):
        ax = ejes[i]
        resultado = cargar_temperatura(kBT)
        if resultado is None:
            ax.text(
                0.5,
                0.5,
                f"kBT = {kBT}\nDatos no disponibles",
                transform=ax.transAxes,
                ha="center",
                va="center",
                fontsize=14,
            )
            ax.set_axis_off()
            continue
        nombre, tiempos_mc, tiempos_nf = resultado
        # No se representa la exponencial a altas temperaturas.
        plot_acumulada(
            ax,
            tiempos_mc,
            tiempos_nf,
            kBT,
            mostrar_teoria=False,
        )
        contador_validas += 1
    # --------------------------------------------------------
    # OCULTAR LOS PANELES SOBRANTES
    # --------------------------------------------------------
    for i in range(len(TEMPERATURAS_ALTAS), len(ejes)):
        ejes[i].set_visible(False)
    if contador_validas == 0:
        print(
            "No se encontraron datos "
            "para las temperaturas altas."
        )
        plt.close(fig)
        return
    # --------------------------------------------------------
    # TÍTULO GENERAL
    # --------------------------------------------------------
    fig.suptitle(
        "Comparación de distribuciones acumuladas "
        "a altas temperaturas\n"
        rf"$N={N},\quad J={J},\quad H={H}$",
        fontsize=21,
        fontweight="bold",
    )
    # --------------------------------------------------------
    # GUARDAR PNG
    # --------------------------------------------------------
    salida_png = (
        CARPETA_PLOTS
        / "comparacion_acumuladas_altas_temperaturas.png"
    )
    fig.savefig(
        salida_png,
        dpi=300,
        bbox_inches="tight",
    )
    print(
        f"\nGráfica de altas temperaturas guardada en: "
        f"{salida_png}"
    )
    if MOSTRAR_GRAFICAS:
        plt.show()
    plt.close(fig)

# ============================================================
# PROGRAMA PRINCIPAL
# ============================================================
def main():
    CARPETA_PLOTS.mkdir(
        parents=True,
        exist_ok=True,
    )
    print(f"Carpeta de datos: {CARPETA_DATOS}")
    # 1. Comparación conjunta a bajas temperaturas.
    plot_acumuladas_bajas_temperaturas()
    # 2. Comparación conjunta a altas temperaturas.
    plot_acumuladas_altas_temperaturas()
    print("\nTodas las gráficas han sido generadas.")
    print(f"Carpeta de salida: {CARPETA_PLOTS}")
if __name__ == "__main__":
    main()
