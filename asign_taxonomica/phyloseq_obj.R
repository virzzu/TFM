setwd("~/Desktop/Master/TFM/git_tfm/asign_taxonomica")
#Analisis basado en: https://rpubs.com/telatin/day3-tutorial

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
#data <- sample(data_complete, 500, replace = F)
metadata_full <- read.csv("/Users/vir/Desktop/Master/TFM/metadata/unified_5var_metadata.tsv", header = TRUE, sep="\t", row.names = "run")
metadata_full <-  metadata_full %>% drop_na()
# Generating a Phyloeq object with Metaphlan4.2 output

common.samples <- intersect(colnames(data), rownames(metadata_full))
metadata <- metadata_full[common.samples, ]
df <- metaphlanToPhyloseq(tax = data, metadat = metadata)
subset_samples()
# Generating random phylogenetic tree and generating new physeq object with df + phylogenetic tree
random_tree <- rtree(ntaxa(df), rooted = T, tip.label = taxa_names(df))
physeq_obj <- merge_phyloseq(df, random_tree)

my_physeq <- physeq_obj

# Sum the values of the feature table (columns)
my_sums <- as.data.frame(sample_sums(my_physeq), optional=FALSE, col.names=c("1"))

# Give to the column a user-friendly name
colnames(my_sums)<-"sample_sums"

# Plot
ggplot(my_sums, aes(x=row.names(my_sums),y=sample_sums)) + 
  geom_point() +
  theme(
    axis.text.x = element_text(angle = 45, hjust=1)
  ) +
  xlab("Samples") + ylab("Counts") + ggtitle("Mothur SOP: Counts per sample")


my_physeq_rare <- rarefy_even_depth(my_physeq, sample.size = min(sample_sums(my_physeq)), rngseed = 19)
# check rarefication effect on library size 
my_rsums<-as.data.frame(sample_sums(my_physeq_rare), optional=FALSE, col.names=c("1"))

colnames(my_rsums)<-"sample_sums"

# Plot
ggplot(my_rsums, aes(x=row.names(my_rsums),y=sample_sums)) + 
  geom_point() +
  theme(
    axis.text.x = element_text(angle = 45, hjust=1)
  ) +xlab("Samples") + ylab("Counts") + ggtitle("Mothur SOP: Rarefaction")


my_alpha <- plot_richness(my_physeq_rare, 
                          measures = c("Observed", "Chao1", "Shannon", "Simpson"),
                          color = "phenotype"
                      ) 
my_alpha


my_physeq_rel <- transform_sample_counts(my_physeq, function(ASV) ASV / sum(ASV))

# agglomerate at Phylum level
my_phyla <- tax_glom(my_physeq_rel,taxrank = "Phylum")

# stacked bar plot for Phyla 
my_bar_phyla <- plot_bar(my_phyla, fill="Phylum") + 
  scale_fill_discrete(na.value="grey90") + 
  ggtitle("Relative abundances at Phylum level") 
my_bar_phyla

# agglomerate at Class level
my_class <- tax_glom(my_physeq_rel,taxrank = "Class")
# stacked bar plot for Class 
my_bar_class <- plot_bar(my_class, fill="Class") + 
  scale_fill_discrete(na.value="grey90") + 
  ggtitle("Relative abundances at Class level") 
my_bar_class

my_genera = tax_glom(my_physeq_rel, "Genus")
my_bar_gen <- plot_bar(my_genera)

my_bar_gen$layers <- my_bar_gen$layers[-1]
# sets maximum relative abundance for figure legend dimensions
maxC<-max(otu_table(my_genera)) 

# replace with bubble plot instead of bars
my_bubble_gen <- my_bar_gen + 
  geom_point(aes_string(x="Sample", y="Genus", size="Abundance", color = "Phylum"), alpha = 0.7) +
  scale_size_continuous(limits = c(0.001,maxC)) +
  xlab("Sample") +
  ylab("Genus") +
  ggtitle("Relative abundances at Genus level") + 
  labs(caption = "Abundances below 0.001 were considered absent")

# Plot
my_bubble_gen

# Bray-curtis MDS
my_ordination <- ordinate(my_physeq_rel, 
                          method="MDS", 
                          distance="bray")

# Prepare plot
my_pcoa <- plot_ordination(my_physeq_rel, 
                           my_ordination)
my_pcoa + 
  geom_point(size=3)


# remove Mock sample
my_noMock <- prune_samples(sample_names(my_physeq_rel)!="Mock",my_physeq_rel)
my_noMock

# Prepare new ordination withouth the mock
my_ordination_mockless <- ordinate(my_noMock, 
                                   method="MDS", 
                                   distance="bray")

# Prepare a new plot
my_pcoa_nomock <- plot_ordination(my_noMock,
                                  my_ordination_mockless)

# And visualize!
my_pcoa_nomock + 
  geom_point(size=3) 


#-------------------------------------------------------------------------------
# ---------------------------------------------------------
# 1. Diversidad Alfa: Agrupación por Fenotipo
# ---------------------------------------------------------
# Pasamos de un gráfico de puntos dispersos a diagramas de caja (boxplots) 
# para visualizar la distribución estadística de la diversidad dentro de cada fenotipo.

my_alpha <- plot_richness(my_physeq_rare, 
                          x = "phenotype", # Forzamos el eje X al factor biológico
                          measures = c("Observed", "Chao1", "Shannon", "Simpson"),
                          color = "phenotype") +
  geom_boxplot(alpha = 0.6) + # Añadimos cajas para ver medianas y cuartiles
  geom_jitter(width = 0.2, alpha = 0.7) + # Jitter para no perder los puntos individuales
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust=1, face="bold")) +
  ggtitle("Alpha Diversity Metrics by Phenotype")

my_alpha


# ---------------------------------------------------------
# 2. Abundancia Relativa (Barras): Agrupación por Fenotipo
# ---------------------------------------------------------
# Si solo pones x="phenotype", ggplot apilará TODAS las muestras de ese fenotipo 
# creando bordes negros densos. Usamos geom_bar nativo para limpiar la vista.

my_bar_phyla <- plot_bar(my_phyla, x="phenotype", fill="Phylum") + 
  # Eliminamos las líneas negras entre muestras del mismo fenotipo
  geom_bar(aes(color=Phylum, fill=Phylum), stat="identity", position="stack") +
  scale_fill_viridis_d(option = "turbo") + # Paleta apta para datos categóricos masivos
  scale_color_viridis_d(option = "turbo") +
  theme_classic() +
  ggtitle("Relative Abundances at Phylum Level across Phenotypes")

my_bar_phyla

df_phyla <- psmelt(my_phyla, phenotype)



# Código de Adrián !!!!!!!



# ---------------------------------------------------------
# 3. Bubble Plot (Géneros): Agrupación por Fenotipo
# ---------------------------------------------------------
# Cambiamos el eje X. Ahora, los puntos representarán la abundancia de un género
# en una muestra específica, pero agrupados en columnas por fenotipo.

my_bubble_gen <- my_bar_gen + 
  # Modificamos aes_string para usar "phenotype" en lugar de "Sample"
  geom_jitter(aes_string(x="phenotype", y="Genus", size="Abundance", color="Phylum"), 
              width = 0.2, alpha = 0.6) + # width=0.2 separa los puntos dentro del fenotipo
  scale_size_continuous(limits = c(0.001, maxC)) +
  theme_light() +
  xlab("Phenotype") + ylab("Genus") +
  ggtitle("Genus Abundance Distribution by Phenotype") + 
  labs(caption = "Abundances below 0.001 were considered absent")

my_bubble_gen


# ---------------------------------------------------------
# 4. Diversidad Beta (PCoA): Elipses de Confianza por Fenotipo
# ---------------------------------------------------------
# El algoritmo MDS proyecta las distancias. Nosotros añadimos la capa visual
# para evaluar si los fenotipos forman clústers distintos.

# (Asegúrate de ejecutar tu código de my_ordination_mockless primero)

my_pcoa_nomock <- plot_ordination(my_noMock, 
                                  my_ordination_mockless, 
                                  color="phenotype") + # Fundamental: colorear por metadato
  geom_point(size=3, alpha=0.8) +
  # Añadimos elipses asumiendo una distribución t-student multivariante (nivel de confianza 95%)
  stat_ellipse(aes(group=phenotype), type="t", linetype=2) +
  theme_bw() +
  ggtitle("PCoA (Bray-Curtis): Clustering by Phenotype")

my_pcoa_nomock

