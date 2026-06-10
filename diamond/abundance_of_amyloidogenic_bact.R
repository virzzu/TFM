# Este script sirve para intentar ver si hay una abundancia de diferencial
# de bacterias que han producido proteínas a amilo génicas que han salido
# significativas.

setwd("~/Desktop/Master/TFM/git_tfm/asign_taxonomica")


library(phyloseq)
library(ape)
library(dplyr) 
library(tibble)
library(readr)


source('./scripts/MyFunctions.R')

# Reading output from Metaphlan3 (the one generate by the perl script)
data_complete <- read.table("./merged_abundance_table.txt", header = TRUE, sep = "\t", fill = TRUE) %>% as_tibble() %>% 
  column_to_rownames("clade_name")
colnames(data_complete) <- gsub("_hostclean", "", colnames(data_complete))
colnames(data_complete) <- gsub("profiled_", "", colnames(data_complete))
data <- data_complete
# data <- sample(data_complete, 500, replace = F)
metadata_full <- read.csv("/Users/vir/Desktop/Master/TFM/metadata/unified_5var_metadata.tsv", header = TRUE, sep="\t", row.names = "run")
metadata_full <-  metadata_full %>% drop_na()
# Generating a Phyloeq object with Metaphlan4.2 output

common.samples <- intersect(colnames(data), rownames(metadata_full))
metadata <- metadata_full[common.samples, ]
df <- metaphlanToPhyloseq(tax = data, metadat = metadata)

# Generating random phylogenetic tree and generating new physeq object with df + phylogenetic tree
random_tree <- rtree(ntaxa(df), rooted = T, tip.label = taxa_names(df))
physeq_obj <- merge_phyloseq(df, random_tree)

my_physeq <- physeq_obj

# -------------------------------------------------------------------------
# INTEGRACIÓN MULTI-ÓMICA: PROTEÍNAS AMILOIDES VS ABUNDANCIA TAXONÓMICA
# -------------------------------------------------------------------------
library(phyloseq)
library(tidyverse)
library(ggpubr)

# 1. Cargar las proteínas significativas
sig_proteins <- read.table("../diamond/significant_proteins_annotated.tsv", 
                           header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 2. Extracción y limpieza de la taxonomía objetivo
# Limpiamos el string para intentar que coincida con el estándar de phyloseq.
# Extraemos todo lo que está entre "s__" y la barra "/"
taxa_of_interest <- sig_proteins %>%
  mutate(
    # 1. Quitamos el prefijo s__
    Species_clean = gsub("s__", "", Taxonomy),
    # 2. Quitamos la barra y todo lo que le sigue (ej. /HRGMv2_2471)
    Species_clean = gsub("/.*", "", Species_clean),
    # 3. Quitamos ese "_B " extraño si existe
    Species_clean = gsub("_B ", " ", Species_clean),
    # 4. LA CLAVE: Cambiamos todos los espacios restantes por guiones bajos
    Species_clean = gsub(" ", "_", Species_clean) 
  ) %>%
  pull(Species_clean) %>%
  unique()

print("Nuevas especies limpias (deben tener guiones bajos):")
print(head(taxa_of_interest))

# -------------------------------------------------------------------------
# 2. Filtrado seguro (Bypass al bug de phyloseq)
# -------------------------------------------------------------------------
# Extraemos el dataframe taxonómico
tax_df <- as.data.frame(tax_table(physeq_obj))

# Encontramos qué ASVs/OTUs coinciden (ignorando NAs)
asvs_a_mantener <- rownames(tax_df)[which(tax_df$Species %in% taxa_of_interest)]

# Podamos el objeto phyloseq con seguridad matemática
physeq_amiloides <- prune_taxa(asvs_a_mantener, physeq_obj)

print("Objeto resultante:")
print(physeq_amiloides)
# =========================================================================
# PAUSA DE SEGURIDAD: Inspecciona tu phyloseq antes de seguir
# Ejecuta en consola: head(tax_table(physeq_obj)[, "Species"])
# ¿El formato coincide EXACTAMENTE con lo impreso arriba? Si no, ajusta el gsub.
# =========================================================================

# 3. Filtrar el objeto Phyloseq
physeq_amiloides <- subset_taxa(physeq_obj, Species %in% taxa_of_interest)
physeq_rel <- transform_sample_counts(physeq_amiloides, function(x) x / sum(x))
df_microbioma <- psmelt(physeq_rel)

# 4. Derretir (Melt) el objeto para análisis con ggplot / dplyr
# psmelt une la tabla de OTUs/ASVs, la taxonomía y la metadata en un solo dataframe largo
df_microbioma <- psmelt(physeq_rel)

# 5. Análisis Estadístico de Abundancia Diferencial (Wilcoxon)
# Sumamos la abundancia por especie y por muestra (por si una especie tiene múltiples ASVs)
df_abundancia <- df_microbioma %>%
  group_by(Sample, phenotype, Species) %>%  # Asegúrate que 'phenotype' es el nombre de tu columna Parkinson/Control
  summarise(Abundance = sum(Abundance), .groups = 'drop')

# 6. Visualización con GGpubr
grafico_bacterias <- ggboxplot(df_abundancia, x = "phenotype", y = "Abundance",
                               fill = "phenotype", palette = "viridis",
                               add = "jitter", add.params = list(size = 1, alpha = 0.5),
                               facet.by = "Species", scales = "free_y",
                               title = "Abundancia de Bacterias Productoras de Amiloides",
                               ylab = "Abundancia Relativa",
                               xlab = "Grupo de Estudio",
                               outlier.shape = NA) +
  stat_compare_means(method = "wilcox.test", label = "p", label.y.npc = "middle", label.x.npc = "middle" )

grafico_bacterias
