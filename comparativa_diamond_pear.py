import os
import glob
import pandas as pd

# 1. Definir las columnas estandar de Diamond (--outfmt 6)
diamond_cols = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore"
]

def load_diamond_results(folder_path, file_pattern, group_name):
    """
    Busca archivos que coincidan con un patron en una carpeta, 
    los lee y los consolida en un unico DataFrame de Pandas.
    """
    # Buscar todos los archivos que coincidan con el patron (ej. *_merged.tsv)
    search_path = os.path.join(folder_path, file_pattern)
    all_files = glob.glob(search_path)
    
    df_list = []
    
    print(f"Encontrados {len(all_files)} archivos para el grupo '{group_name}'...")
    
    for file in all_files:
        # Extraer el ID de la muestra del nombre del archivo (ej. ERR9830061)
        filename = os.path.basename(file)
        sample_id = filename.split('_')[0]
        
        try:
            # Leer el archivo TSV (sin cabecera)
            df = pd.read_csv(file, sep='\t', names=diamond_cols, header=None)
            
            # Añadir metadatos cruciales para agrupar luego en las graficas
            df['sample_id'] = sample_id  
            df['source_file'] = group_name # Etiqueta: 'Merged', 'R1' o 'R2'
            
            df_list.append(df)
            
        except Exception as e:
            print(f"Advertencia: No se pudo leer {filename} - {e}")
            
    # Concatenar todos los DataFrames de la lista en uno solo
    if df_list:
        combined_df = pd.concat(df_list, ignore_index=True)
        return combined_df
    else:
        print(f"ERROR: No se cargaron datos para {group_name}.")
        return pd.DataFrame(columns=diamond_cols + ['sample_id', 'source_file'])

# =====================================================================
# EJECUCION PRINCIPAL
# =====================================================================

# 2. Definir las rutas (Ajusta estas rutas a las tuyas reales)
ruta_merged = "/shared/home/vgarcia/diamond_stuff/with_merge/PRJEB53401/"
ruta_raw    = "/shared/home/vgarcia/diamond_stuff/without_merge/PRJEB53401/"

print("--- Iniciando extraccion de datos ---")

# 3. Cargar el grupo Merged
df_merged = load_diamond_results(ruta_merged, "*_merged.tsv", "Merged")

# 4. Cargar los grupos R1 y R2
df_r1 = load_diamond_results(ruta_raw, "*_R1.tsv", "R1")
df_r2 = load_diamond_results(ruta_raw, "*_R2.tsv", "R2")

# 5. Consolidar R1 y R2 en el DataFrame Raw maestro
df_raw = pd.concat([df_r1, df_r2], ignore_index=True)

# 6. Limpieza de seguridad: Convertir E-value y Bitscore a numericos explicitamente
for df in [df_merged, df_raw]:
    df['evalue'] = pd.to_numeric(df['evalue'], errors='coerce')
    df['bitscore'] = pd.to_numeric(df['bitscore'], errors='coerce')
    df['length'] = pd.to_numeric(df['length'], errors='coerce')

# 7. Imprimir resumen para verificar que todo ha ido bien
print("\n--- Resumen de la Carga de Datos ---")
print(f"Total hits en el grupo MERGED:  {len(df_merged):,}")
print(f"Total hits en el grupo RAW:     {len(df_raw):,} (R1: {len(df_r1):,} | R2: {len(df_r2):,})")

print("\nPrimeras filas de df_merged (Vista previa):")
print(df_merged[['qseqid', 'sseqid', 'length', 'evalue', 'sample_id', 'source_file']].head())

# -------------------------- FASE 2: Visualizacion -------------------------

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
    palette={"Merged": "#2ca02c", "R1": "#1f77b4", "R2": "#ff7f0e"},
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

print("\n--- Iniciando Fase 3: Analisis de Diversidad y Sensibilidad ---")

# =====================================================================
# 1. CaLCULO DE LA RIQUEZA (Hits unicos por Muestra)
# =====================================================================
# Agrupamos por ID de muestra y por origen del archivo, y contamos los GENOME_ID unicos
riqueza_df = df_all.groupby(['sample_id', 'source_file'])['sseqid'].nunique().reset_index()
riqueza_df.rename(columns={'sseqid': 'unique_proteins'}, inplace=True)

# Crear la figura para la Fase 3 (2 subgraficos)
fig2, axes2 = plt.subplots(1, 2, figsize=(14, 6))

# GRaFICA A: Boxplot de riqueza por muestra
sns.boxplot(
    data=riqueza_df, 
    x='source_file', 
    y='unique_proteins',
    palette={"Merged": "#2ca02c", "R1": "#1f77b4", "R2": "#ff7f0e"},
    ax=axes2[0]
)
# Añadimos los puntos reales de cada muestra por encima para ver la dispersion
sns.stripplot(
    data=riqueza_df, 
    x='source_file', 
    y='unique_proteins', 
    color='black', 
    alpha=0.3, 
    jitter=True, 
    ax=axes2[0]
)

axes2[0].set_title('A. Proteinas unicas por Muestra (Riqueza)', fontweight='bold')
axes2[0].set_ylabel('Nº de GENOME_IDs distintos')
axes2[0].set_xlabel('Origen de la secuencia')


# =====================================================================
# 2. CaLCULO DE LA CURVA DE RAREFACCIoN (Acumulacion de descubrimientos)
# =====================================================================
def calcular_rarefaccion(df, origen, iteraciones=5):
    """
    Simula el descubrimiento de proteinas añadiendo muestras al azar.
    Lo hace 'n' iteraciones y devuelve la curva promedio.
    """
    muestras = df[df['source_file'] == origen]['sample_id'].unique()
    curvas = []
    
    for i in range(iteraciones):
        np.random.shuffle(muestras) # Mezclar el orden de las muestras
        acumulado = []
        descubiertas = set()
        
        for m in muestras:
            # Obtener las proteinas de esta muestra especifica
            proteinas_muestra = set(df[(df['source_file'] == origen) & (df['sample_id'] == m)]['sseqid'])
            descubiertas.update(proteinas_muestra) # Añadir al "saco" global
            acumulado.append(len(descubiertas))
            
        curvas.append(acumulado)
        
    # Devolver la media a lo largo de las iteraciones
    return np.mean(curvas, axis=0)

print("Calculando curvas de rarefaccion (esto puede tardar unos segundos)...")

# Calculamos las curvas para los tres grupos
curva_merged = calcular_rarefaccion(df_all, "Merged")
curva_r1 = calcular_rarefaccion(df_all, "R1")
curva_r2 = calcular_rarefaccion(df_all, "R2")

# Eje X: Numero de muestras añadidas (1 a 59)
eje_x = np.arange(1, len(curva_merged) + 1)

# GRaFICA B: Grafico de lineas (Rarefaccion)
axes2[1].plot(eje_x, curva_merged, label='Merged', color="#2ca02c", linewidth=2.5)
axes2[1].plot(eje_x, curva_r1, label='R1', color="#1f77b4", linewidth=2.5, linestyle='--')
axes2[1].plot(eje_x, curva_r2, label='R2', color="#ff7f0e", linewidth=2.5, linestyle=':')

axes2[1].set_title('B. Curva de Acumulacion (Saturacion)', fontweight='bold')
axes2[1].set_ylabel('Total de GENOME_IDs acumulados')
axes2[1].set_xlabel('Numero de muestras procesadas')
axes2[1].legend()

# Ajustar y guardar
plt.tight_layout()
plt.savefig("Fase3_Diversidad_Rarefaccion.png", dpi=300)
print("Grafica guardada exitosamente como 'Fase3_Diversidad_Rarefaccion.png'")

plt.show()

print("\n--- Iniciando Fase 4: Evaluacion de la Redundancia (Doble Conteo) ---")

# =====================================================================
# 1. CaLCULO DE ABUNDANCIAS TOTALES POR PROTEiNA
# =====================================================================
# Contamos cuantos hits totales tiene cada GENOME_ID en el flujo Merged
abund_merged = df_all[df_all['source_file'] == 'Merged'].groupby('sseqid').size().reset_index(name='hits_merged')

# Contamos cuantos hits totales tiene cada GENOME_ID en el flujo Raw (sumando R1 y R2)
abund_raw = df_all[df_all['source_file'].isin(['R1', 'R2'])].groupby('sseqid').size().reset_index(name='hits_raw')

# Unimos ambas tablas usando el ID de la proteina como ancla (inner join)
df_abundancia = pd.merge(abund_merged, abund_raw, on='sseqid', how='inner')

print(f"Comparando {len(df_abundancia):,} proteinas encontradas por ambos metodos...")

# =====================================================================
# 2. GRaFICA DE DISPERSIoN (Scatter Plot)
# =====================================================================
fig3, ax3 = plt.subplots(figsize=(8, 8))

# Dibujar los puntos (cada punto es una proteina distinta)
sns.scatterplot(
    data=df_abundancia, 
    x='hits_merged', 
    y='hits_raw', 
    alpha=0.4, 
    color='purple',
    edgecolor=None,
    ax=ax3
)

# 3. Dibujar las lineas de referencia matematicas
# Obtenemos los limites para dibujar las lineas correctamente
max_val = max(df_abundancia['hits_merged'].max(), df_abundancia['hits_raw'].max())
min_val = min(df_abundancia['hits_merged'].min(), df_abundancia['hits_raw'].min())

limites = [min_val, max_val]

# Linea 1: Igualdad 1:1 (y = x). Si los metodos fueran iguales, los puntos caerian aqui.
ax3.plot(limites, limites, color='black', linestyle='--', linewidth=2, label='Acuerdo perfecto (y = x)')

# Linea 2: Doble Conteo (y = 2x). Si Raw cuenta todo dos veces, los puntos caeran aqui.
ax3.plot(limites, [x * 2 for x in limites], color='red', linestyle=':', linewidth=2, label='Doble conteo (y = 2x)')

# 4. Ajustes de la grafica
# Ponemos los ejes en escala logaritmica porque las abundancias biologicas varian enormemente
ax3.set_xscale('log')
ax3.set_yscale('log')

ax3.set_title('Impacto de la Redundancia en la Cuantificacion', fontweight='bold', fontsize=14)
ax3.set_xlabel('Abundancia con PEAR (Merged) [Escala Log]')
ax3.set_ylabel('Abundancia sin PEAR (R1 + R2) [Escala Log]')
ax3.legend(loc='upper left')

# Forzar que la grafica sea un cuadrado perfecto
ax3.set_aspect('equal', 'box')

plt.tight_layout()
plt.savefig("Fase4_Redundancia_Abundancia.png", dpi=300)
print("Grafica guardada exitosamente como 'Fase4_Redundancia_Abundancia.png'")

plt.show()

import scipy.stats as stats

print("\n--- Iniciando Fase 5: Validacion Estadistica ---")

# =====================================================================
# 1. PREPARACIoN DE DATOS (Diseño Pareado)
# =====================================================================
# Calculamos la longitud media de alineamiento por muestra para Merged y para Raw
mean_length_merged = df_all[df_all['source_file'] == 'Merged'].groupby('sample_id')['length'].mean()
mean_length_raw = df_all[df_all['source_file'].isin(['R1', 'R2'])].groupby('sample_id')['length'].mean()

# Alineamos las dos series en una tabla para asegurarnos de que comparamos
# exactamente la misma muestra biologica procesada de dos formas distintas
paired_data = pd.DataFrame({
    'Merged': mean_length_merged, 
    'Raw': mean_length_raw
}).dropna()

print(f"Realizando analisis estadistico sobre {len(paired_data)} muestras pareadas...")

# =====================================================================
# 2. PRUEBA DE NORMALIDAD (Test de Shapiro-Wilk)
# =====================================================================
# Para tests pareados, comprobamos la normalidad de las DIFERENCIAS entre grupos
diferencias = paired_data['Merged'] - paired_data['Raw']
stat_shapiro, p_shapiro = stats.shapiro(diferencias)

print("\n>> Test de Normalidad (Shapiro-Wilk) sobre las diferencias:")
print(f"   p-value = {p_shapiro:.2e}")

# =====================================================================
# 3. PRUEBA DE HIPoTESIS (T-Test Pareado o Wilcoxon)
# =====================================================================
alpha = 0.05  # Nivel de significancia del 5%

if p_shapiro > alpha:
    print("   [Info] La distribucion es normal. Procediendo con T-Test Pareado...")
    stat_test, p_value = stats.ttest_rel(paired_data['Merged'], paired_data['Raw'])
    nombre_test = "T-Test Pareado"
else:
    print("   [Info] La distribucion NO es normal. Procediendo con Test de Rangos de Wilcoxon...")
    stat_test, p_value = stats.wilcoxon(paired_data['Merged'], paired_data['Raw'])
    nombre_test = "Test de Wilcoxon (Signed-Rank)"

# =====================================================================
# 4. REPORTE CIENTiFICO FINAL
# =====================================================================
media_merged = paired_data['Merged'].mean()
media_raw = paired_data['Raw'].mean()

print("\n" + "="*50)
print("             REPORTE ESTADiSTICO FINAL")
print("="*50)
print(f"Metrica evaluada: Longitud media de alineamiento (Aminoacidos)")
print(f"Test aplicado:    {nombre_test}")
print(f"Estadistico:      {stat_test:.4f}")
print(f"P-value:          {p_value:.2e}")
print("-" * 50)
print(f"Media global Grupo MERGED: {media_merged:.2f} aa")
print(f"Media global Grupo RAW:    {media_raw:.2f} aa")
print("-" * 50)

# El veredicto automatico
if p_value < alpha:
    if media_merged > media_raw:
        print("CONCLUSIoN: Se rechaza la hipotesis nula (H0).")
        print("El ensamblado con PEAR incrementa de forma ESTADiSTICAMENTE SIGNIFICATIVA")
        print("la longitud media de los alineamientos en Diamond frente a las lecturas sin procesar.")
    else:
        print("CONCLUSIoN: Se rechaza la hipotesis nula, pero el flujo Raw fue superior (Inesperado).")
else:
    print("CONCLUSIoN: No se puede rechazar la hipotesis nula.")
    print("No hay diferencias estadisticamente significativas entre ambos flujos.")
print("="*50 + "\n")


print("\n--- Iniciando Fase 6: Simulacion de Strict Concordant Mapping ---")

# =====================================================================
# 0. DEFINIR LAS MUESTRAS (El paso que faltaba)
# =====================================================================
# Obtenemos la lista unica de IDs de muestra que si tienen merge
muestras_con_merge = df_merged['sample_id'].unique()

# =====================================================================
# 1. FILTRADO CONCORDANTE ESTRICTO
# =====================================================================
# Nos aseguramos de usar solo las muestras pareadas (las 59 que tienen merge)
df_r1_paired = df_r1[df_r1['sample_id'].isin(muestras_con_merge)]
df_r2_paired = df_r2[df_r2['sample_id'].isin(muestras_con_merge)]

# Hacemos una interseccion (Inner Join) entre R1 y R2 buscando coincidencias exactas
# Tienen que tener la misma lectura (qseqid) apuntando a la misma proteina (sseqid)
hits_concordantes = pd.merge(
    df_r1_paired[['sample_id', 'qseqid', 'sseqid']],
    df_r2_paired[['sample_id', 'qseqid', 'sseqid']],
    on=['sample_id', 'qseqid', 'sseqid'],
    how='inner'
).drop_duplicates()

# Para el analisis, recuperamos la informacion completa de esos hits desde R1
df_strict = pd.merge(df_r1_paired, hits_concordantes, on=['sample_id', 'qseqid', 'sseqid'], how='inner')
df_strict['source_file'] = 'Strict_Concordant'

# =====================================================================
# 2. CaLCULO DE PeRDIDA DE DATOS
# =====================================================================
# Contamos cuantas secuencias/lecturas unicas consiguieron un hit en cada metodo
total_lecturas_r1 = df_r1_paired['qseqid'].nunique()
total_lecturas_strict = df_strict['qseqid'].nunique()
total_lecturas_merged = df_merged['qseqid'].nunique()

# Calculamos los porcentajes de retencion respecto al archivo R1 "en crudo"
retencion_strict = (total_lecturas_strict / total_lecturas_r1) * 100 if total_lecturas_r1 > 0 else 0
retencion_merged = (total_lecturas_merged / total_lecturas_r1) * 100 if total_lecturas_r1 > 0 else 0

# Evaluamos la longitud media resultante
media_len_strict = df_strict['length'].mean()
media_len_merged = df_merged['length'].mean()

# =====================================================================
# 3. REPORTE DE PeRDIDAS
# =====================================================================
print("\n" + "="*60)
print(" COMPARATIVA: PEAR (Merged) vs STRICT CONCORDANT (R1=R2)")
print("="*60)
print(f"1. Total de lecturas unicas con hits en R1 original: {total_lecturas_r1:,}")
print(f"2. Lecturas rescatadas con 'Strict Concordant':      {total_lecturas_strict:,} ({retencion_strict:.1f}%)")
print(f"3. Lecturas rescatadas gracias a PEAR (Merged):      {total_lecturas_merged:,} ({retencion_merged:.1f}%)")
print("-" * 60)
perdida = total_lecturas_merged - total_lecturas_strict
print(f">> El mapeo concordante pierde {perdida:,} lecturas utiles")
print(f">> que PEAR si es capaz de identificar correctamente.")
print("-" * 60)
print("LONGITUD Y CALIDAD:")
print(f"-> Longitud media Strict Concordant (basada en R1): {media_len_strict:.1f} aa")
print(f"-> Longitud media PEAR (Merged):                    {media_len_merged:.1f} aa")
print("="*60 + "\n")