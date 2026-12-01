
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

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
    # FIGURA
    # --------------------------------------------------------

    fig, axes = plt.subplots(
        2, 3,
        figsize=(15, 9)
    )

    relacion_texto = f"{relacion:.2f}".replace(".", ",")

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
        ("Glauber", datos_g),
        ("N-Fold Way", datos_nf)
    ]

    # --------------------------------------------------------
    # REPRESENTACIÓN DE LAS CURVAS
    # --------------------------------------------------------

    for fila, (nombre_algoritmo, datos) in enumerate(algoritmos):

        t = datos.iloc[:, 0]

        for columna, (nombre_variable, indice_media, indice_error) in enumerate(variables):

            ax = axes[fila, columna]

            media = datos.iloc[:, indice_media]
            error = datos.iloc[:, indice_error]

            # ------------------------------------------------
            # CURVA DE LA MEDIA
            # ------------------------------------------------

            linea, = ax.plot(
                t,
                media,
                linewidth=1.5,
                label="Media",
                zorder=3
            )

            # ------------------------------------------------
            # BANDA DE ERROR CONTINUA
            # ------------------------------------------------

            banda = ax.fill_between(
                t,
                media - error,
                media + error,
                facecolor="lightblue",
                alpha=0.8,
                edgecolor="none",
                label=r"Error estadístico ($\pm 1\sigma$)",
                zorder=2
            )

            # ------------------------------------------------
            # TÍTULOS Y EJES
            # ------------------------------------------------

            ax.set_title(nombre_variable)
            ax.set_xlabel("Tiempo (MCSS)")
            ax.grid(True, alpha=0.3)

            if columna == 0:
                ax.set_ylabel(nombre_algoritmo)

            # ------------------------------------------------
            # LEYENDA
            # ------------------------------------------------

            ax.legend(
                handles=[linea, banda],
                loc="best"
            )

            # ------------------------------------------------
            # INFORMACIÓN DE LOS ERRORES
            # ------------------------------------------------

            error_maximo = error.max()
            error_medio = error.mean()
            rango_variable = media.max() - media.min()

            print(
                f"T={relacion:.2f} Tc | "
                f"{nombre_algoritmo} | "
                f"{nombre_variable}"
            )

            print(f"    Error máximo: {error_maximo:.6e}")
            print(f"    Error medio:  {error_medio:.6e}")
            print(f"    Rango:        {rango_variable:.6e}")

    # --------------------------------------------------------
    # AJUSTES FINALES
    # --------------------------------------------------------

    plt.tight_layout(rect=[0, 0, 1, 0.95])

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
