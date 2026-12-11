from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

# ============================================================
# CONFIGURACIÓN
# ============================================================
BASE = Path(__file__).resolve().parent
CARPETA_DATOS = BASE / "../data_results"
CARPETA_PLOTS = BASE / "../plot_results"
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
DELIMITADOR = None
SALTAR_FILAS = 0
NUM_BINS = 60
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
        skiprows=SALTAR_FILAS,
        ndmin=2,
    )
    if datos.size == 0 or datos.shape[1] != 4:
        raise ValueError(
            f"{archivo}: se esperan cuatro columnas."
        )
    tiempos = datos[:, 3]
    if not np.all(np.isfinite(tiempos)) or np.any(tiempos < 0):
        raise ValueError(
            f"{archivo}: hay tiempos MCSS no válidos."
        )
    return tiempos

# ============================================================
# CARGAR AMBOS MÉTODOS PARA UNA TEMPERATURA
# ============================================================

def cargar_temperatura(kBT):
    nombre = (
        f"N={N}_J={J:.6f}_H={H:.6f}_kBT={kBT:.6f}"
    )
    archivo_mc = CARPETA_DATOS / f"{nombre}.csv"
    archivo_nfold = CARPETA_DATOS / f"N-FW_{nombre}.csv"
    if not archivo_mc.exists():
        print(f"No existe: {archivo_mc}")
        return None
    if not archivo_nfold.exists():
        print(f"No existe: {archivo_nfold}")
        return None
    tiempos_mc = leer_tiempos(archivo_mc)
    tiempos_nfold = leer_tiempos(archivo_nfold)
    return nombre, tiempos_mc, tiempos_nfold

# ============================================================
# CONFIGURACIÓN DE LOS EJES
# ============================================================

def configurar_ejes(ax):
    # Eliminar notación científica del eje X
    formato_x = ScalarFormatter(useOffset=False)
    formato_x.set_scientific(False)
    # Eliminar notación científica del eje Y
    formato_y = ScalarFormatter(useOffset=False)
    formato_y.set_scientific(False)
    ax.xaxis.set_major_formatter(formato_x)
    ax.yaxis.set_major_formatter(formato_y)
    ax.tick_params(axis="both", labelsize=12)
    ax.grid(
        axis="both",
        alpha=0.25,
        linewidth=0.8,
    )
    ax.set_axisbelow(True)
    ax.set_ylim(bottom=0)

# ============================================================
# FUNCIÓN GENERAL PARA REPRESENTAR HISTOGRAMAS
# ============================================================

def plot_histograma(
    ax,
    tiempos,
    bins,
    color,
    nombre_metodo,
    kBT,
    theta=None,
    tau_teoria=None,
):
    media = np.mean(tiempos)
    varianza = (
        np.var(tiempos, ddof=1)
        if len(tiempos) > 1
        else np.nan
    )
    # --------------------------------------------------------
    # HISTOGRAMA
    # --------------------------------------------------------
    ax.hist(
        tiempos,
        bins=bins,
        density=True,
        color=color,
        edgecolor="white",
        linewidth=0.7,
        alpha=0.85,
    )
    # --------------------------------------------------------
    # AJUSTE EXPONENCIAL, SI PROCEDE
    # --------------------------------------------------------
    if theta is not None and tau_teoria is not None:
        densidad_teoria = (
            np.exp(-tau_teoria / theta) / theta
        )
        ax.plot(
            tau_teoria,
            densidad_teoria,
            color="black",
            linestyle="--",
            linewidth=2.2,
            label=(
                r"Exponencial ajustada: "
                r"$e^{-\tau/\theta}/\theta$"
                + "\n"
                + rf"$\theta={theta:.2f}$ MCSS"
            ),
        )
        ax.legend(
            loc="lower right",
            fontsize=11,
        )
        ax.set_xlim(left=0)
    # --------------------------------------------------------
    # RECUADRO ESTADÍSTICO
    # --------------------------------------------------------
    texto = (
        f"Media = {media:.4f} MCSS\n"
        f"Varianza = {varianza:.4f} MCSS²\n"
        f"Simulaciones = {len(tiempos)}"
    )
    ax.text(
        0.97,
        0.95,
        texto,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=11,
        bbox=dict(
            boxstyle="round",
            facecolor="white",
            edgecolor="gray",
            alpha=0.95,
        ),
    )
    # --------------------------------------------------------
    # TÍTULOS Y EJES
    # --------------------------------------------------------
    ax.set_title(
        rf"{nombre_metodo} — $k_BT={kBT:g}$",
        fontsize=15,
        fontweight="bold",
    )
    ax.set_xlabel(
        r"Tiempo hasta alcanzar $M=0$, $\tau$ (MCSS)",
        fontsize=12,
    )
    configurar_ejes(ax)
    # --------------------------------------------------------
    # RESULTADOS POR TERMINAL
    # --------------------------------------------------------
    print(f"\n{nombre_metodo}")
    print(f"Media = {media:.6f} MCSS")
    print(f"Varianza = {varianza:.6f} MCSS²")
    if len(tiempos) > 1:
        error_media = np.sqrt(varianza / len(tiempos))
        print(f"Error estándar = {error_media:.6f} MCSS")
    return media, varianza

# ============================================================
# 1. COMPARACIÓN CON LA EXPONENCIAL A BAJAS TEMPERATURAS
# ============================================================

def plot_comparacion_bajas_temperaturas():
    fig, ejes = plt.subplots(
        len(TEMPERATURAS_TEORIA),
        2,
        figsize=(15, 4.2 * len(TEMPERATURAS_TEORIA)),
        sharex="row",
        sharey="row",
        squeeze=False,
        constrained_layout=True,
    )

    contador_validas = 0

    for i, kBT in enumerate(TEMPERATURAS_TEORIA):
        ax_mc, ax_nfold = ejes[i]
        resultado = cargar_temperatura(kBT)

        if resultado is None:
            for ax in (ax_mc, ax_nfold):
                ax.text(
                    0.5, 0.5,
                    f"kBT = {kBT:.6f}\nDatos no disponibles",
                    transform=ax.transAxes,
                    ha="center", va="center", fontsize=14,
                )
                ax.set_axis_off()
            continue

        _, tiempos_mc, tiempos_nfold = resultado
        tiempos_conjuntos = np.concatenate([tiempos_mc, tiempos_nfold])

        # Mismos intervalos y ajuste exponencial para ambos métodos.
        bins = np.histogram_bin_edges(tiempos_conjuntos, bins=NUM_BINS)
        theta = np.mean(tiempos_conjuntos)

        if theta > 0:
            tau_teoria = np.linspace(0, np.max(tiempos_conjuntos), 1500)
        else:
            theta = None
            tau_teoria = None

        print(f"\n========== kBT = {kBT:.6f} ==========")
        if theta is not None:
            print(f"Theta del ajuste conjunto = {theta:.6f} MCSS")

        plot_histograma(
            ax_mc, tiempos_mc, bins, COLOR_MC,
            "Monte Carlo Convencional", kBT, theta, tau_teoria,
        )
        plot_histograma(
            ax_nfold, tiempos_nfold, bins, COLOR_NFOLD,
            "N-fold way", kBT, theta, tau_teoria,
        )

        ax_mc.set_ylabel(
            r"Densidad de probabilidad (MCSS$^{-1}$)", fontsize=12,
        )
        # Mostrar la escala horizontal en las dos gráficas de cada fila.
        for ax in (ax_mc, ax_nfold):
            ax.tick_params(axis="x", labelbottom=True)

        contador_validas += 1

    if contador_validas == 0:
        print("No se encontraron datos a bajas temperaturas.")
        plt.close(fig)
        return

    fig.suptitle(
        "Comparación de distribuciones con la exponencial a bajas temperaturas\n"
        rf"$N={N},\quad J={J},\quad H={H}$",
        fontsize=22,
        fontweight="bold",
    )

    salida = CARPETA_PLOTS / "comparacion_distribuciones_bajas_temperaturas.png"
    fig.savefig(salida, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\nGráfica guardada en: {salida.resolve()}")


# ============================================================
# 2. COMPARACIÓN CONJUNTA A ALTAS TEMPERATURAS
# ============================================================

def plot_comparacion_altas_temperaturas():
    fig, ejes = plt.subplots(
        len(TEMPERATURAS_ALTAS),
        2,
        figsize=(15, 19),
        sharex="row",
        sharey="row",
        constrained_layout=True,
    )
    contador_validas = 0
    for i, kBT in enumerate(TEMPERATURAS_ALTAS):
        ax_mc = ejes[i, 0]
        ax_nfold = ejes[i, 1]
        resultado = cargar_temperatura(kBT)
        # ----------------------------------------------------
        # COMPROBAR DISPONIBILIDAD DE DATOS
        # ----------------------------------------------------
        if resultado is None:
            for ax in (ax_mc, ax_nfold):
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
        nombre, tiempos_mc, tiempos_nfold = resultado
        tiempos_conjuntos = np.concatenate([
            tiempos_mc,
            tiempos_nfold,
        ])
        bins = np.histogram_bin_edges(
            tiempos_conjuntos,
            bins=NUM_BINS,
        )
        print(f"\n========== kBT = {kBT} ==========")
        # ----------------------------------------------------
        # MONTE CARLO CONVENCIONAL
        # ----------------------------------------------------
        media_mc, var_mc = plot_histograma(
            ax_mc,
            tiempos_mc,
            bins,
            COLOR_MC,
            "Monte Carlo Convencional",
            kBT,
        )
        # ----------------------------------------------------
        # N-FOLD WAY
        # ----------------------------------------------------
        media_nfold, var_nfold = plot_histograma(
            ax_nfold,
            tiempos_nfold,
            bins,
            COLOR_NFOLD,
            "N-fold way",
            kBT,
        )
        ax_mc.set_ylabel(
            r"Densidad de probabilidad (MCSS$^{-1}$)",
            fontsize=12,
        )
        # ----------------------------------------------------
        # DIFERENCIAS ESTADÍSTICAS
        # ----------------------------------------------------
        print(
            f"\nDiferencia absoluta de medias = "
            f"{abs(media_mc - media_nfold):.6f} MCSS"
        )
        print(
            f"Diferencia absoluta de varianzas = "
            f"{abs(var_mc - var_nfold):.6f} MCSS²"
        )
        contador_validas += 1
    # --------------------------------------------------------
    # TÍTULO GENERAL
    # --------------------------------------------------------
    fig.suptitle(
        "Comparación de distribuciones a altas temperaturas\n"
        rf"$N={N},\quad J={J},\quad H={H}$",
        fontsize=22,
        fontweight="bold",
    )
    if contador_validas == 0:
        print("No se encontraron datos a altas temperaturas.")
        plt.close(fig)
        return
    # --------------------------------------------------------
    # GUARDAR IMAGEN
    # --------------------------------------------------------
    salida = (
        CARPETA_PLOTS
        / "comparacion_distribuciones_altas_temperaturas.png"
    )
    fig.savefig(
        salida,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)
    print(f"\nGráfica guardada en: {salida.resolve()}")

# ============================================================
# MAIN
# ============================================================

def main():
    CARPETA_PLOTS.mkdir(
        parents=True,
        exist_ok=True,
    )
    # 1. Gráfica conjunta a bajas temperaturas
    plot_comparacion_bajas_temperaturas()
    # 2. Gráfica conjunta a altas temperaturas
    plot_comparacion_altas_temperaturas()
    print("\nTodas las gráficas han sido generadas.")
if __name__ == "__main__":
    main()
