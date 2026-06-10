setwd("~/Desktop/Master/TFM/git_tfm/diamond")
# Normalizar los datos de los hits


# 1. Cargar librerías
library(tidyverse)
library(ggpubr) # Para visualización fácil con stats

# 2. Cargar Datos
# Matriz de conteos brutos
raw_counts_PRJNA762484 <- read.table("amyloid_raw_matrix_PRJNA762484.tsv", 
                          header = TRUE, row.names = 1, sep = "\t", check.names = FALSE) %>%
                          rownames_to_column(var = "Protein")
colnames(raw_counts_PRJNA762484) <- gsub("_hostclean_merged", "", colnames(raw_counts_PRJNA762484)) #limpiar nombres para que cuadren con la metadata

raw_counts_PRJEB53401 <- read.table("amyloid_raw_matrix_PRJEB53401.tsv", 
                                     header = TRUE, row.names = 1, sep = "\t", check.names = FALSE) %>%
  rownames_to_column(var = "Protein")
colnames(raw_counts_PRJEB53401) <- gsub("_hostclean_merged", "", colnames(raw_counts_PRJEB53401)) #limpiar nombres para que cuadren con la metadata

raw_counts_PRJEB53403 <- read.table("amyloid_raw_matrix_PRJEB53403.tsv", 
                                    header = TRUE, row.names = 1, sep = "\t", check.names = FALSE) %>%
  rownames_to_column(var = "Protein")
colnames(raw_counts_PRJEB53403) <- gsub("_hostclean_merged", "", colnames(raw_counts_PRJEB53403)) #limpiar nombres para que cuadren con la metadata

raw_counts_PRJNA834801 <- read.table("amyloid_raw_matrix_PRJNA834801.tsv", 
                                    header = TRUE, row.names = 1, sep = "\t", check.names = FALSE) %>%
  rownames_to_column(var = "Protein")
colnames(raw_counts_PRJNA834801) <- gsub("_hostclean_merged", "", colnames(raw_counts_PRJNA834801)) #limpiar nombres para que cuadren con la metadata

list_raw_counts <- list(
  raw_counts_PRJNA762484,
  raw_counts_PRJNA834801,
  raw_counts_PRJEB53401,
  raw_counts_PRJEB53403
)

raw_counts <- list_raw_counts %>%
  reduce(full_join, by = "Protein") %>%
  replace(is.na(.), 0) %>% # Reemplazo de NA por 0 (No detección biológica)
  column_to_rownames(var = "Protein") %>%
  as.matrix() # Convertimos a matriz para optimizar operaciones algebraicas

# --- 2. Consolidación de Tamaños de Biblioteca (Library Sizes) ---

# Totales de SeqKit (formato: file, format, type, num_seqs, sum_len...)
# Ajustamos para quedarnos solo con SampleID y num_seqs

library_size_PRJEB53401 <- read.table("library_size_PRJEB53401.tsv", header = TRUE) %>%
  filter(file != "file") %>%
  mutate(
          SampleID = basename(as.character(file)),
          SampleID = gsub("_hostclean_merged.assembled.fastq", "", SampleID),
          num_seqs = as.numeric(as.character(num_seqs))
          ) %>% 
  select(SampleID, num_seqs)

library_size_PRJEB53403 <- read.table("library_size_PRJEB53403.tsv", header = TRUE) %>%
  filter(file != "file") %>%
  mutate(
          SampleID = basename(as.character(file)),
          SampleID = gsub("_hostclean_merged.assembled.fastq", "", SampleID),
          num_seqs = as.numeric(as.character(num_seqs))
          ) %>% 
  select(SampleID, num_seqs)

library_size_PRJNA762484 <- read.table("library_size_PRJNA762484.tsv", header = TRUE) %>%
  filter(file != "file") %>%
  mutate(
          SampleID = basename(as.character(file)),
          SampleID = gsub("_hostclean_merged.assembled.fastq", "", SampleID),
          num_seqs = as.numeric(as.character(num_seqs))
          ) %>% 
  select(SampleID, num_seqs)

library_size_PRJNA834801 <- read.table("library_size_PRJNA834801.tsv", header = TRUE) %>%
  filter(file != "file") %>%
  mutate(
          SampleID = basename(as.character(file)),
          SampleID = gsub("_hostclean_merged.assembled.fastq", "", SampleID),
          num_seqs = as.numeric(as.character(num_seqs))
          ) %>% 
  select(SampleID, num_seqs)

list_lib_sizes <- list(
  library_size_PRJNA762484,
  library_size_PRJNA834801,
  library_size_PRJEB53401,
  library_size_PRJEB53403
)

lib_sizes <- bind_rows(list_lib_sizes)

# Metadata (Asegúrate de que el nombre del archivo sea correcto)
metadata <- read.csv("/Users/vir/Desktop/Master/TFM/metadata/unified_5var_metadata.tsv", header = TRUE, sep="\t", row.names = "run") 

# -------------------------------------------------------------------------
# 3. Sincronización (Crucial para que los cálculos no fallen)
# -------------------------------------------------------------------------


common_samples <- intersect(colnames(raw_counts), lib_sizes$SampleID)
common_samples <- intersect(common_samples, rownames(metadata))



raw_counts <- raw_counts[, common_samples]
lib_sizes <- lib_sizes[match(common_samples, lib_sizes$SampleID), ]

metadata_clean <- metadata[common_samples, ]

# -------------------------------------------------------------------------
# 4. Normalización CPM (Counts Per Million)
# -------------------------------------------------------------------------
# CPM = (hits_Proteina / Total_Reads_PEAR) * 1e6
cpm_matrix <- sweep(raw_counts, 2, lib_sizes$num_seqs, "/") * 1e6

# -------------------------------------------------------------------------
# 5. Análisis de Carga Total de Amiloides
# -------------------------------------------------------------------------
# Sumamos todos los amiloides por muestra para ver la "Carga Total"
amyloid_load <- data.frame(
  SampleID = colnames(cpm_matrix),
  Total_CPM = colSums(cpm_matrix),
  Group = metadata_clean$phenotype
)

# Comprobar normalidad
library(nortest)
cpm_traspuesta <- as.data.frame(t(cpm_matrix))
cpm_traspuesta_control <- cpm_traspuesta[metadata_clean$phenotype == "control", ]
cpm_traspuesta_pd      <- cpm_traspuesta[metadata_clean$phenotype == "pd", ]

p_lillie_control <- sapply(cpm_traspuesta_control, function(col) {
  if (var(col) == 0 || length(col) <= 4) return(0) # Forzar no-normalidad si falla el control técnico
  return(nortest::lillie.test(col)$p.value)
})

p_lillie_pd <- sapply(cpm_traspuesta_pd, function(col) {
  if (var(col) == 0 || length(col) <= 4) return(0)
  return(nortest::lillie.test(col)$p.value)
})

# 4. Consolidación de Decisiones Estadísticas de forma Vectorizada
# Evitamos el uso de bucles for aprovechando el álgebra de vectores de R
norm_cpm_proteins <- data.frame(
  Protein          = names(p_lillie_control),
  P_Lillie_Control = round(p_lillie_control, 4),
  P_Lillie_PD      = round(p_lillie_pd, 4),
  stringsAsFactors = FALSE
) %>%
  mutate(
    # Aplicamos la regla lógica condicional vectorizada
    Modelo_Elegido = ifelse(P_Lillie_Control > 0.05 & P_Lillie_PD > 0.05, 
                            "Paramétrico (t-test)", "No Paramétrico (Wilcoxon)")
  )
norm_cpm_proteins

#-------------------------------------------------------
# Buscar outliers

# RosnerTest (asume norm)
library(EnvStats)
#k es el número de outliers sospechosos
outliers_test <- rosnerTest(amyloid_load$Total_CPM, k=150)
outliers_test

# Outlier by Z-scores > 3 or 4

amyloid_pd <- amyloid_load %>% filter(amyloid_load$Group=='pd')
amyloid_control <- amyloid_load %>% filter(amyloid_load$Group=='control')

sd_pd <- sd(amyloid_pd$Total_CPM)
sd_4_pd <-  4 * sd_pd

sd_control <- sd(amyloid_control$Total_CPM)
sd_4_control <- 4 * sd_control

# Test de Wilcoxon (Mann-Whitney)
# No asume que los datos siguen una campana de Gauss
test_result <- wilcox.test(Total_CPM ~ Group, data = amyloid_load)
print(test_result)



# -------------------------------------------------------------------------
# 6. Visualización
# -------------------------------------------------------------------------
q1 <- quantile(amyloid_load$Total_CPM, 0.25, na.rm = TRUE)
q3 <- quantile(amyloid_load$Total_CPM, 0.75, na.rm = TRUE)
iqr <- q3 - q1
upper_limit_zoom <- q3 + 1.5 * iqr
limite_visual_y <- upper_limit_zoom * 2.0

grafico_carga <- ggboxplot(amyloid_load, x = "Group", y = "Total_CPM",
                           fill = "Group", palette = "viridis",
                           # Reducimos el tamaño del jitter y su opacidad para que no sature el plot
                           add = "jitter", add.params = list(size = 1, alpha = 0.5), 
                           title = "Carga Total de Proteínas Amiloidogénicas",
                           ylab = "Abundancia Relativa (CPM)",
                           xlab = "Grupo de Estudio",
                           # Ocultamos los puntos negros por defecto de los outliers 
                           # ya que el jitter se encargará de mostrar la densidad real
                           outlier.shape = NA) +
  
  # Añadimos la estadística. Fíjate que posicionamos el label DENTRO de nuestra nueva ventana
  stat_compare_means(method = "wilcox.test", label.y = limite_visual_y * 0.95) +
  
  # LA CLAVE COMPUTACIONAL: Hacemos zoom sobre el eje Y. 
  # Esto NO altera el df_load, solo la cámara con la que miramos los datos.
  coord_cartesian(ylim = c(0, limite_visual_y))
grafico_carga
#Sin zoom (tema outliers)
ggboxplot(amyloid_load, x = "Group", y = "Total_CPM",
          fill = "Group", palette = "viridis",
          add = "jitter", 
          title = "Carga Total de Proteínas Amiloidogénicas",
          ylab = "Abundancia Relativa (CPM)",
          xlab = "Grupo de Estudio") +
  stat_compare_means(method = "wilcox.test", label.y = max(amyloid_load$Total_CPM) * 1.1)


# -------------------------------------------------------------------------
# 7. Análisis Diferencial: Proteína por Proteína
# -------------------------------------------------------------------------

# Análisis por Tipo de Proteína Amiloide (Formato Largo)

# 1. Convertimos la matriz en dataframe y sacamos los nombres de las filas a una columna
cpm_df <- as.data.frame(cpm_matrix) %>%
  rownames_to_column(var = "Protein")

# 2. Pivotamos de formato ancho a largo
# Esto creará 3 columnas: Protein, SampleID, y el valor de CPM
amyloid_long <- cpm_df %>%
  pivot_longer(
    cols = -Protein, # Pivotamos todas las columnas EXCEPTO la de "Protein"
    names_to = "SampleID",
    values_to = "CPM"
  )

# 3. Extraemos de la metadata solo lo que necesitamos y la preparamos
meta_mini <- metadata_clean %>%
  rownames_to_column(var = "SampleID") %>%
  select(SampleID, phenotype) # Solo nos quedamos con ID y el grupo

# 4. Unimos (Join) ambas tablas usando SampleID como puente
amyloid_type <- amyloid_long %>%
  left_join(meta_mini, by = "SampleID") %>%
  rename(Group = phenotype) %>% # Renombramos a "Group" por comodidad
  drop_na(Group) # Por si acaso, eliminamos cualquier fila sin grupo asignado

# -------------------------------------------------------------------------
# 1. Recalcular resultados usando la MEDIA y un pseudoconteo bajo
# -------------------------------------------------------------------------
differential_results <- amyloid_type %>%
  group_by(Protein) %>%
  summarise(
    # Usamos mean() en lugar de median()
    # Sumamos un pseudoconteo muy bajo (1e-20) ideal para datos de CPM pequeños
    Media_PD = mean(CPM[Group == "pd"], na.rm = TRUE) + 1e-20,
    Media_Control = mean(CPM[Group == "control"], na.rm = TRUE) + 1e-20,
    
    # Mantenemos el test de Wilcoxon que es resistente a estos ceros
    p_value = wilcox.test(CPM ~ Group)$p.value,
    .groups = 'drop'
  ) %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    # Calculamos el log2FC basado en las medias
    log2FC = log2(Media_PD / Media_Control) 
  )

# 2. Formatear para EnhancedVolcano
differential_results <- as.data.frame(differential_results)


# 4. Filtrar y guardar solo las proteínas que son realmente significativas (FDR < 0.05)
significant_proteins <- differential_results %>%
  filter(FDR < 0.05)

# Ver la tabla de resultados finales en la consola
print(significant_proteins)

# -------------------------------------------------------------------------
# 8. Visualización de las Proteínas Significativas
# -------------------------------------------------------------------------

# Extraemos solo los nombres de las proteínas que pasaron el filtro estadístico
top_proteins <- significant_proteins$Protein

# Si hay proteínas significativas, las graficamos
if(length(top_proteins) > 0) {
  
  # Filtramos nuestros datos largos para quedarnos solo con las proteínas top
  amyloid_top_data <- amyloid_type %>%
    filter(Protein %in% top_proteins)
  
  # BOXPLOTS ----------------------------------------------------------------
  # Creamos un panel de boxplots
  grafico_diferencial <- ggboxplot(amyloid_top_data, x = "Group", y = "CPM",
                                   fill = "Group", palette = "jco",
                                   add = "jitter", size = 0.5,
                                   facet.by = "Protein", # ¡Magia! Crea un mini-gráfico para cada proteína
                                   scales = "free_y",    # Permite que el eje Y se adapte a cada proteína
                                   title = "Proteínas Amiloidogénicas Significativamente Alteradas",
                                   ylab = "Abundancia Relativa (CPM)",
                                   xlab = "") +
    # Añadimos las estrellitas de significancia (*, **, ***)
    stat_compare_means(method = "wilcox.test", label = "p.signif")
  
  print(grafico_diferencial)
  
} else {
  print("No se encontraron proteínas individuales significativas tras la corrección FDR.")
}


# -----------------------------VOLCANO PLOT ------------------------------------
# 1. Convertir el "tibble" a un data.frame clásico (EnhancedVolcano los prefiere)
differential_results <- as.data.frame(differential_results)

# 2. Forzar explícitamente las columnas clave a formato numérico puro
differential_results$log2FC <- as.numeric(as.character(differential_results$log2FC))
differential_results$FDR <- as.numeric(as.character(differential_results$FDR))


library(EnhancedVolcano)
library(ggrepel)

volcano_plot_final <- EnhancedVolcano(
  differential_results,
  lab = differential_results$Protein, 
  x = 'log2FC',                       
  y = 'FDR',
  xlim = c(-10, 10),
  ylim = c(0, 7.5),
  pCutoff = 0.05,                     
  FCcutoff = 1,                     
  title = 'Abundancia Diferencial de Amiloides',
  subtitle = 'Enfermedad de Parkinson vs Controles',
  caption = 'Umbrales: FDR < 0.05 y |Log2FC| > 1',
  ylab = bquote(~-Log[10] ~ italic(FDR)), 
  pointSize = 1.0,
  labSize = 0,                      
  colAlpha = 0.8,                     
  col = c("grey80", "#756150", "orange", "#FF82CD"),
  drawConnectors = FALSE,
  widthConnectors = 0.5,
  colConnectors = 'black',
  legendPosition = 'right',
  legendLabSize = 10,
  legendIconSize = 4.0
)

volcano_plot_final

