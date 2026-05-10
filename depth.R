library(ggplot2)
library(tidyr)
library(dplyr)
library(readr)
setwd("/home/mhervas/TFM")
list.files()

depth_auris <- read.table("depth_qc.tsv", header = TRUE)
depth_alb <- read.table("depth_qc_alb.tsv", header = TRUE)

colnames(depth_albicans) <- c("Sample", "n_reads", "mean_read_length", "var_length_read")

readr::write_excel_csv2(depth_auris, "depth_auris.csv")
readr::write_excel_csv2(depth_alb, "depth_albicans.csv")
