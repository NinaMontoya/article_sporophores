
###ANÁLISIS DE SECUENCIAS DE ESPOROFOROS: TAXONOMÍA, MICROBIOTA NUCLÉO,
### GRUPOS DIFERENCIALMENTE ABUNDANTES.

#Especificar ruta
setwd("/Users/ninamontoya/Desktop/mixomicetos/esporoforos/analisisR/")

#Cargar librerías
library(MicroBioMeta)
library(dplyr)
library(tibble)
library(ggplot2)

#Cargar tabla
table <- read.delim("/Users/ninamontoya/Desktop/mixomicetos/esporoforos/analisisR/table_esporoforos_filtered.txt", row.names = 1, check.names = FALSE)

#Cargar taxonomía
taxonomy <- read.delim("/Users/ninamontoya/Desktop/mixomicetos/esporoforos/analisisR/taxonomy_esporoforos.tsv", check.names = FALSE) %>%
  dplyr::select(-Confidence) %>%
  rename(taxonomy = Taxon) %>% #renombrar la columna Taxon antes de unir
  column_to_rownames(var="OTUID")

#Comprobar renombre de columna
colnames(taxonomy)

#Cargar metadata
metadata <- read.delim("/Users/ninamontoya/Desktop/mixomicetos/esporoforos/analisisR/metadata_esporoforos.txt", check.names = FALSE)

#Filtrar y ordenar datos
samples_order <- metadata$OTUID[metadata$OTUID %in% colnames(table)]
table_order <- table[, samples_order]
metadata_order <- metadata[metadata$OTUID %in% samples_order, ]

#Unir tabla y taxonomia
otu <- merge_feature_taxonomy(table = table_order,
                              taxonomy = taxonomy)

#Barplot de abundancia taxonómica
barplot <- abundance_bar_plot(table = otu,
                              metadata = metadata_order,
                              taxonomy_db = "silva",
                              level = "genus",
                              top_n = 10,
                              x_col = "Individuo",
                              facet_by = "Microbiota",
                              add_remained = TRUE,
                              label = "Genus",
                              palette = "safe"
                              )

ggsave("barplot.png", barplot, width = 12, height = 6,)

#Heatmap de grupos taxonómicos
png("heatmap_esporoforos.png", width = 12, height = 6, res = 300, units = "in")
abundance_heatmap_plot(table = otu,
                       metadata = metadata_order,
                       top_n =20,
                       condition1 = "Microbiota", 
                       show_column_names = FALSE,
                       feature_prefix = "ASV"
                       )

dev.off()

#Microbioma core
#Venn plot
venn<- venn_plot(table = otu,
                 metadata = metadata,
                 merge_by = "Microbiota",
                 min_prevalence = 0.6
)

ggsave("venn.png", venn, width = 8, height = 6,)

#Grupos diferencialmente abundantes
#Ancom
ancom<- ancombc_plot(table = otu,
                     metadata = metadata,
                     group_col = "Microbiota",
                     level = "family",
                     min_prevalence = 0.5,
                     p_adjust_method = "BH")


ggsave("ancom.png", ancom, width = 8, height = 6,)

#Random forest
random<- random_forest_lollipop_plot(table = otu,
                                     metadata = metadata,
                                     top_n = 20,
                                     variable_to_predict = "Microbiota"
                                     )

ggsave("random.png", random, width = 8, height = 6,)






