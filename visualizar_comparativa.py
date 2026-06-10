import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

print("\n--- Iniciando Fase 2: Analisis de Calidad de Alineamiento ---")

# 1. Unir ambos DataFrames en uno solo maestro para facilitar las graficas en Seaborn
df_all = pd.concat([df_merged, df_raw], ignore_index=True)

# 2. Transformacion matematica: Escala Logaritmica del E-value
# Como el E-value puede ser 0 (o tan pequeño que python lo lee como 0), 
# sumamos un valor minusculo (1e-300) para evitar errores de log(0).
df_all['log_evalue'] = -np.log10(df_all['evalue'] + 1e-300)

# Configurar el estilo cientifico de las graficas
sns.set_theme(style="ticks", context="paper", font_scale=1.2)

# Crear una figura con 3 subgraficos (1 fila, 3 columnas)
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# =====================================================================
# GRaFICA A: Violin Plot - Distribucion de Longitudes
# =====================================================================
sns.violinplot(
    data=df_all, 
    x='source_file', 
    y='length', 
    palette={"Merged": "#9af09a", "R1": "#6cb7ec", "R2": "#fb93ea"},
    ax=axes[0]
)
axes[0].set_title('A. Longitud del Alineamiento', fontweight='bold')
axes[0].set_ylabel('Aminoacidos alineados')
axes[0].set_xlabel('Origen de la secuencia')

# =====================================================================
# GRaFICA B: Boxplot - Bit-score (Robustez general)
# =====================================================================
sns.boxplot(
    data=df_all, 
    x='source_file', 
    y='bitscore', 
    showfliers=False, # Ocultamos los outliers para ver mejor la "caja" principal
    palette={"Merged": "#2ca02c", "R1": "#1f77b4", "R2": "#ff7f0e"},
    ax=axes[1]
)
axes[1].set_title('B. Distribucion del Bit-score', fontweight='bold')
axes[1].set_ylabel('Bit-score')
axes[1].set_xlabel('Origen de la secuencia')

# =====================================================================
# GRaFICA C: Boxplot - E-value transformado (-log10)
# =====================================================================
sns.boxplot(
    data=df_all, 
    x='source_file', 
    y='log_evalue', 
    showfliers=False,
    palette={"Merged": "#2ca02c", "R1": "#1f77b4", "R2": "#ff7f0e"},
    ax=axes[2]
)
axes[2].set_title('C. Significancia Estadistica (-log10 E-value)', fontweight='bold')
axes[2].set_ylabel('-log10(E-value) [Mas alto es mejor]')
axes[2].set_xlabel('Origen de la secuencia')

# Ajustar el espacio entre graficas para que no se superpongan
plt.tight_layout()

# Guardar la grafica en alta calidad (300 dpi) lista para un paper o reporte
plt.savefig("Fase2_Calidad_Alineamiento.png", dpi=300)
print("Grafica guardada exitosamente como 'Fase2_Calidad_Alineamiento.png'")

# Mostrar la grafica en pantalla (si estas usando un Jupyter Notebook o entorno visual)
plt.show()