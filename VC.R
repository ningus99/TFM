# Variant calling alignment 
# Librerias
library(ggplot2)
library(tidyr)
library(dplyr)
library(readr)
setwd("/data/tfm/C_albicans/alignments")
setwd("/data/tfm/C_auris/alignments/2x2_alignments/00220x00443")
setwd("/home/mhervas/TFM/Candida_auris")

# Datos de las muestras 
samples_auris <- read.delim("/home/mhervas/TFM/Candida_auris/samples.txt", header = FALSE)
samples_auris_2x2 <- read.delim("/home/mhervas/TFM/Candida_auris/samples_2x2_1.txt", header = FALSE)
colnames(samples_auris) <- c("Sample")
colnames(samples_auris_2x2) <- c("Sample")
samples_alb <- read.delim("/home/mhervas/TFM/Candida_albicans/samples.txt", header = FALSE)
colnames(samples_alb) <- c("Sample")

# Datos de curación fastp 
data_fastp <- read_table("todos_summary.stats", locale = locale(decimal_mark = ","))
colnames(data_fastp) <- c("Sample", "n_reads", "mean_read_length", "var_length_read")
data_fastp <- data_fastp %>% mutate(ID = sub("_.*", "", Sample)) %>% 
relocate(ID, .before = everything())


# Datos cobertura y variantes
cov_auris <- read_table("coverage_summary.tsv", locale = locale(decimal_mark = ","))
cov_alb <- read_table("coverage_summary.tsv", locale = locale(decimal_mark = "."))

alig_sum_auris <- read.delim("alignment_summary.tsv")
alig_sum_alb <- read.delim("alignment_summary.tsv")

vars <- read.delim("00220_20X__00443_200X.variants.csq.tsv")

# Cálculo de log2 ratio de cobertura (aneuploidias)
cov_alb$mean_coverage <- as.numeric(cov_alb$mean_coverage)
cov_alb <- cov_alb %>% filter(chromosome != "CP017630.1") %>% group_by(sample) %>% 
mutate(log2_ratio = log2(mean_coverage / median(mean_coverage)))
chr_map <- c(
  "CP017623.1" = "chr1",
  "CP017624.1" = "chr2",
  "CP017625.1" = "chr3",
  "CP017626.1" = "chr4",
  "CP017627.1" = "chr5",
  "CP017628.1" = "chr6",
  "CP017629.1" = "chr7",
  "CP017630.1" = "chrR"
)

cov_alb$chromosome <- recode(cov_alb$chromosome, !!!chr_map)

expected <- c(
  "1N" = -1,
  "2N" = 0,
  "3N" = log2(3/2),
  "4N" = 1
)

cov_alb <- cov_alb %>%
  rowwise() %>%
  mutate(
    ploidy = names(expected)[which.min(abs(log2_ratio - expected))]
  ) %>%
  ungroup()

cov_alb_ploidy <- cov_alb$sample[cov_alb$ploidy == "3N"] 
cov_alb_ploidy <- cov_alb[cov_alb$sample %in% cov_alb_ploidy, ]

# Grafico de cobertura por cromosoma
ggplot(cov_alb_ploidy, aes(x = chromosome, y = mean_coverage)) +
  geom_col() +
  facet_wrap(~ sample, scales = "free_y", ncol = 3) +
  theme_bw(base_size = 14) +  # aumenta tamaño general
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(size = 12),  # nombres de muestras
    axis.title = element_text(size = 12)
  )

ggsave("coverage_by_chromosome.png", width = 10, height = 6)


# Búqueda de genes de chroquetas e integración de variantes 

vars_tot <- data.frame()
for (s in samples_auris_2x2$Sample){

file <- file.path(
    paste0(s),
    paste0(s, ".variants.csq.tsv")
  )

file <- read.delim(file)

vars <- file %>% filter(CHROM == "CM076440.1" & POS >= 1474722 & POS <= 1476296) %>% 
filter(!grepl("synonymous", BCSQ)) %>% mutate(sample = s)    ### Introducir pocisiones de los genes de chroquetas 

vars_tot <- rbind(vars_tot, vars)
} 
vars_tot <- vars_tot %>% select(sample, everything())

options(width = 10000)

# Variant calling Chroquetas 
# Extracción de variantes de cada muestra 

Chroquetas_auris_tot_00809 <- data.frame()

for (s in samples_auris_2x2$Sample) {

  file <- file.path(
    paste0(s, "_ChroQueTas"),
    paste0("contigs.ChroQueTaS.AMR_summary.txt")
  )
  
  df <- read.delim(file)
  
  df <- df %>% 
    mutate(Sample = s) %>% 
    select(Sample, everything())
  
  Chroquetas_auris_tot_00809 <- rbind(Chroquetas_auris_tot_00809, df)
}

Chroquetas_auris_tot_00809$AA_query[Chroquetas_auris_tot_00809$AA_query == "FALSE"] <- "F"

Chroquetas_filt <- Chroquetas_Cauris[
  grepl("^(00809|01022)", Chroquetas_Cauris$Sample),
]

readr::write_excel_csv2(Chroquetas_auris_tot, "Chroquetas_auris.csv")


unique(Chroquetas_Calbicans$Fungicide_resistance)
