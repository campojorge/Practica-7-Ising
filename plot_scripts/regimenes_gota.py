from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch


# ============================================================
# 1. CONFIGURACION
# ============================================================

BASE = Path(__file__).resolve().parent

DATA_DIR = (BASE / "../data_results").resolve()
OUTPUT_DIR = (BASE / "../plot_results/nucleation").resolve()

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

J = 1.0

REGIMENES = {
    "SD": {
        "nombre": "Single Droplet",
        "L": 32,
        "H": -0.3,
        "T": 1.361511,
    },
    "MD": {
        "nombre": "Multi Droplet",
        "L": 128,
        "H": -0.6,
        "T": 1.815348,
    },
    "SF": {
        "nombre": "Strong Field",
        "L": 64,
        "H": -4.5,
        "T": 1.361511,
    },
    "CE": {
        "nombre": "Coexistence",
        "L": 8,
        "H": -0.05,
        "T": 1.701889,
    },
}

PORCENTAJES = [
    100, 98, 95, 90, 75, 50, 25, 0
]


# ============================================================
# 2. ESTILO DE LAS GRAFICAS
# ============================================================

plt.rcParams.update({
    "font.size": 14,
    "axes.titlesize": 16,
    "axes.labelsize": 16,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 15,
    "figure.titlesize": 21,
    "savefig.facecolor": "white",
})

COLOR_POSITIVO = "#2166AC"
COLOR_NEGATIVO = "#D73027"

cmap = ListedColormap([
    COLOR_NEGATIVO,
    COLOR_POSITIVO
])

norm = BoundaryNorm(
    [-1.5, 0, 1.5],
    cmap.N
)


# ============================================================
# 3. FUNCION PARA OBTENER EL PREFIJO
# ============================================================

def obtener_prefijo(parametros):

    L = parametros["L"]
    H = parametros["H"]
    T = parametros["T"]

    return (
        f"N-FW_L={L}_J={J:.6f}"
        f"_H={H:.6f}_kBT={T:.6f}"
    )


# ============================================================
# 4. LEER CONFIGURACION Y CABECERA
# ============================================================

def leer_configuracion(archivo):

    metadata = {}

    with open(archivo, "r") as f:

        for linea in f:

            if not linea.startswith("#"):
                break

            contenido = linea[1:].strip()

            if "=" in contenido:

                clave, valor = contenido.split("=", 1)

                metadata[clave.strip()] = valor.strip()

    red = np.loadtxt(
        archivo,
        comments="#",
        dtype=int
    )

    tiempo = float(metadata["MCSS"])
    m = float(metadata["m"])

    return red, tiempo, m


# ============================================================
# 5. CONFIGURACIONES DE ESPINES PARA CADA REGIMEN
# ============================================================

for regimen, parametros in REGIMENES.items():

    prefijo = obtener_prefijo(parametros)

    fig, axes = plt.subplots(
        2, 4,
        figsize=(15, 9.5)
    )

    axes = axes.flatten()

    for ax, porcentaje in zip(axes, PORCENTAJES):

        archivo = DATA_DIR / (
            f"{prefijo}_m={porcentaje}.dat"
        )

        if not archivo.exists():

            print(f"No encontrado: {archivo}")

            ax.set_axis_off()
            continue

        red, tiempo, m = leer_configuracion(archivo)

        ax.imshow(
            red,
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
            aspect="equal"
        )

        ax.set_title(
            rf"$m={m:.3f}$"
            "\n"
            rf"$t={tiempo:.4g}$ MCSS",
            fontsize=15,
            pad=8
        )

        ax.set_xticks([])
        ax.set_yticks([])


    # --------------------------------------------------------
    # TITULO PRINCIPAL
    # --------------------------------------------------------

    fig.suptitle(
        f"{parametros['nombre']} ({regimen})",
        fontsize=23,
        fontweight="bold",
        y=0.98
    )


    # --------------------------------------------------------
    # SUBTITULO SIN BARRAS VERTICALES
    # --------------------------------------------------------

    fig.text(
        0.5,
        0.935,
        rf"$L={parametros['L']}$"
        rf"     $J={J}$"
        rf"     $H={parametros['H']}$"
        rf"     $k_BT={parametros['T']:.6f}$",
        ha="center",
        va="center",
        fontsize=16
    )


    # --------------------------------------------------------
    # LEYENDA DE LOS ESPINES
    # --------------------------------------------------------

    elementos_leyenda = [
        Patch(
            facecolor=COLOR_POSITIVO,
            label=r"$s_i=+1$"
        ),
        Patch(
            facecolor=COLOR_NEGATIVO,
            label=r"$s_i=-1$"
        )
    ]

    fig.legend(
        handles=elementos_leyenda,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.025),
        ncol=2,
        fontsize=15,
        frameon=False
    )


    # --------------------------------------------------------
    # AJUSTE MANUAL DE LOS ESPACIOS
    # --------------------------------------------------------

    fig.subplots_adjust(
        left=0.025,
        right=0.975,
        bottom=0.10,
        top=0.855,
        wspace=0.10,
        hspace=0.45
    )


    # --------------------------------------------------------
    # GUARDADO DE LA FIGURA
    # --------------------------------------------------------

    salida = OUTPUT_DIR / (
        f"configuraciones_{regimen}.png"
    )

    fig.savefig(
        salida,
        dpi=300,
        bbox_inches="tight",
        pad_inches=0.15
    )

    plt.close(fig)

    print(f"Guardado: {salida}")


# ============================================================
# 6. EVOLUCION TEMPORAL DE LA MAGNETIZACION
# ============================================================

fig, axes = plt.subplots(
    2, 2,
    figsize=(14, 10)
)

axes = axes.flatten()

for ax, (regimen, parametros) in zip(
    axes, REGIMENES.items()
):

    prefijo = obtener_prefijo(parametros)

    archivo = DATA_DIR / (
        f"{prefijo}_evolution.csv"
    )

    if not archivo.exists():

        print(f"No encontrado: {archivo}")

        ax.set_axis_off()
        continue

    datos = np.loadtxt(
        archivo,
        comments="#",
        ndmin=2
    )

    iteraciones = datos[:, 0]
    tiempo = datos[:, 1]
    M = datos[:, 2]
    m = datos[:, 3]


    # --------------------------------------------------------
    # REPRESENTACION DE LA MAGNETIZACION
    # --------------------------------------------------------

    ax.plot(
        tiempo,
        m,
        color=COLOR_POSITIVO,
        linewidth=1.5
    )

    ax.axhline(
        0,
        color="black",
        linestyle="--",
        linewidth=1
    )


    # --------------------------------------------------------
    # TITULO Y SUBTITULO SIN BARRAS VERTICALES
    # --------------------------------------------------------

    ax.set_title(
        f"{parametros['nombre']} ({regimen})",
        fontsize=17,
        fontweight="bold",
        pad=32
    )

    ax.text(
        0.5,
        1.025,
        rf"$L={parametros['L']}$"
        rf"    $J={J}$"
        rf"    $H={parametros['H']}$"
        rf"    $k_BT={parametros['T']:.4f}$",
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=13
    )


    # --------------------------------------------------------
    # EJES
    # --------------------------------------------------------

    ax.set_xlabel("Tiempo (MCSS)")
    ax.set_ylabel(r"$M(t)/N$")

    ax.set_ylim(-0.05, 1.05)
    ax.set_xlim(left=0)

    ax.grid(
        True,
        linestyle="--",
        alpha=0.40
    )

    ax.ticklabel_format(
        axis="x",
        style="sci",
        scilimits=(-3, 4)
    )


# ------------------------------------------------------------
# TITULO GENERAL
# ------------------------------------------------------------

fig.suptitle(
    "Evolución de la magnetización en los distintos regímenes",
    fontsize=21,
    fontweight="bold",
    y=0.98
)


# ------------------------------------------------------------
# AJUSTE DE LOS ESPACIOS
# ------------------------------------------------------------

fig.subplots_adjust(
    left=0.09,
    right=0.97,
    bottom=0.09,
    top=0.85,
    wspace=0.25,
    hspace=0.55
)


# ------------------------------------------------------------
# GUARDADO
# ------------------------------------------------------------

salida = OUTPUT_DIR / "magnetizacion_regimenes.png"

fig.savefig(
    salida,
    dpi=300,
    bbox_inches="tight",
    pad_inches=0.15
)

print(f"Guardado: {salida}")

