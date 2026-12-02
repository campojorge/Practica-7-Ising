
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# ============================================================
# RUTAS
# ============================================================

base_dir = Path(__file__).resolve().parent.parent

data_dir = base_dir / "data_results"
output_dir = base_dir / "plot_results"

output_dir.mkdir(parents=True, exist_ok=True)

# ============================================================
# TEMPERATURAS
# ============================================================

temperaturas = [
    1.361511,
    1.474970,
    1.588430,
    1.701889,
    1.815348
]

relaciones_T_Tc = [
    0.60,
    0.65,
    0.70,
    0.75,
    0.80
]

# ============================================================
# COLORES
# ============================================================

color_glauber = "tab:blue"
color_nfold = "tab:orange"

color_error_glauber = "lightblue"
color_error_nfold = "moccasin"

# ============================================================
# FUNCIÓN PARA LEER LOS DATOS
# ============================================================

def leer_datos(archivo):

    df = pd.read_csv(
        archivo,
        sep=r"[,\s]+",
        comment="#",
        header=None,
        engine="python"
    )

    df = df.dropna(how="all")
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna()

    if df.shape[1] != 9:
        raise ValueError(
            f"El archivo {archivo.name} tiene "
            f"{df.shape[1]} columnas en lugar de 9."
        )

    if df.empty:
        raise ValueError(
            f"El archivo {archivo.name} no contiene datos."
        )

    return df

# ============================================================
# REPRESENTACIÓN GRÁFICA
# ============================================================

for kBT, relacion in zip(temperaturas, relaciones_T_Tc):

    # --------------------------------------------------------
    # NOMBRES DE LOS ARCHIVOS
    # --------------------------------------------------------

    archivo_glauber = data_dir / (
        f"Test2_Glauber_N=64_J=1.000000_H=-0.300000_"
        f"kBT={kBT:.6f}.csv"
    )

    archivo_nfold = data_dir / (
        f"Test2_N-NF_N=64_J=1.000000_H=-0.300000_"
        f"kBT={kBT:.6f}.csv"
    )

    # --------------------------------------------------------
    # LECTURA DE DATOS
    # --------------------------------------------------------

    datos_g = leer_datos(archivo_glauber)
    datos_nf = leer_datos(archivo_nfold)

    # --------------------------------------------------------
    # FIGURA: 1 FILA Y 3 COLUMNAS
    # --------------------------------------------------------

    fig, axes = plt.subplots(
        1, 3,
        figsize=(17, 5)
    )

    relacion_texto = f"{relacion:.1f}".replace(".", ",")

    fig.suptitle(
        f"Comparación Glauber y N-Fold Way "
        f"(T = {relacion_texto} Tc)",
        fontsize=16
    )

    # --------------------------------------------------------
    # VARIABLES A REPRESENTAR
    # --------------------------------------------------------

    variables = [
        ("Magnetización", 1, 6),
        ("Energía", 3, 7),
        ("Capacidad calorífica", 5, 8)
    ]

    algoritmos = [
        (
            "Glauber",
            datos_g,
            color_glauber,
            color_error_glauber
        ),
        (
            "N-Fold Way",
            datos_nf,
            color_nfold,
            color_error_nfold
        )
    ]

    # --------------------------------------------------------
    # REPRESENTACIÓN DE LAS CURVAS
    # --------------------------------------------------------

    for columna, (nombre_variable, indice_media, indice_error) in enumerate(variables):

        ax = axes[columna]

        # Dibujamos primero las bandas de error
        for nombre_algoritmo, datos, color, color_error in algoritmos:

            t = datos.iloc[:, 0]
            media = datos.iloc[:, indice_media]
            error = datos.iloc[:, indice_error]

            ax.fill_between(
                t,
                media - error,
                media + error,
                facecolor=color_error,
                alpha=0.8,
                edgecolor="none",
                zorder=1
            )

        # Dibujamos después las curvas de las medias
        for nombre_algoritmo, datos, color, color_error in algoritmos:

            t = datos.iloc[:, 0]
            media = datos.iloc[:, indice_media]

            ax.plot(
                t,
                media,
                color=color,
                linewidth=1.5,
                label=nombre_algoritmo,
                zorder=3
            )

        # ----------------------------------------------------
        # TÍTULOS Y EJES
        # ----------------------------------------------------

        ax.set_title(nombre_variable)
        ax.set_xlabel("Tiempo (MCSS)")
        ax.grid(True, alpha=0.3)

        if columna == 0:
            ax.set_ylabel("Magnitud")

        # ----------------------------------------------------
        # INFORMACIÓN DE LOS ERRORES
        # ----------------------------------------------------

        for nombre_algoritmo, datos, color, color_error in algoritmos:

            error = datos.iloc[:, indice_error]

            print(
                f"T={relacion:.2f} Tc | "
                f"{nombre_algoritmo} | "
                f"{nombre_variable} | "
                f"Error máximo = {error.max():.6e}"
            )

    # --------------------------------------------------------
    # LEYENDA GENERAL
    # --------------------------------------------------------

    elementos_leyenda = [
        Line2D(
            [0], [0],
            color=color_glauber,
            linewidth=1.8,
            label="Glauber"
        ),
        Patch(
            facecolor=color_error_glauber,
            alpha=0.8,
            label=r"Error Glauber ($\pm 1\sigma$)"
        ),
        Line2D(
            [0], [0],
            color=color_nfold,
            linewidth=1.8,
            label="N-Fold Way"
        ),
        Patch(
            facecolor=color_error_nfold,
            alpha=0.8,
            label=r"Error N-Fold Way ($\pm 1\sigma$)"
        )
    ]

    fig.legend(
        handles=elementos_leyenda,
        loc="lower center",
        ncol=4,
        bbox_to_anchor=(0.5, -0.02),
        frameon=True
    )

    # --------------------------------------------------------
    # AJUSTES FINALES
    # --------------------------------------------------------

    plt.tight_layout(rect=[0, 0.10, 1, 0.92])

    # --------------------------------------------------------
    # GUARDAR IMAGEN
    # --------------------------------------------------------

    nombre_salida = (
        f"Comparacion_Glauber_NFold_kBT={kBT:.6f}.png"
    )

    ruta_salida = output_dir / nombre_salida

    plt.savefig(
        ruta_salida,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print(f"\nImagen guardada: {ruta_salida}\n")

print("\nTodas las imágenes se han generado correctamente.")
