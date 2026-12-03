#!/usr/bin/env Rscript
# QDNAseq + ACE: 1000-kbp bins, penalty 0.25
library(ACE)
library(Biobase)
library(QDNAseq)
library(QDNAseq.hg38)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
output_dir <- args[1]
bam_file <- args[2]
sample_name <- args[3]

set.seed(67)

# QDNAseq filtering + segmentation
bins <- QDNAseq::getBinAnnotations(binSize = 1000, genome = "hg38")
read_counts <- QDNAseq::binReadCounts(bins, bamfiles = bam_file, bamnames = sample_name)
read_counts_filtered <- QDNAseq::applyFilters(read_counts, residual = TRUE, blacklist = TRUE)
read_counts_filtered <- QDNAseq::estimateCorrection(read_counts_filtered)
copy_numbers <- QDNAseq::correctBins(read_counts_filtered)
copy_numbers <- QDNAseq::normalizeBins(copy_numbers)
copy_numbers <- QDNAseq::smoothOutlierBins(copy_numbers)
copy_numbers_segmented <- QDNAseq::segmentBins(copy_numbers, transformFun = "sqrt")
copy_numbers_segmented <- QDNAseq::normalizeSegmentedBins(copy_numbers_segmented)

# Fit with ACE
ace_model <- ACE::singlemodel(
    template = copy_numbers_segmented,
    QDNAseqobjectsample = 1,
    penalty = 0.25
)

cnv_calls <- ACE::ACEcall(
  copy_numbers_segmented,
  QDNAseqobjectsample = 1,
  cellularity = ace_model$minima[which.min(ace_model$rerror)],
  standard = ace_model$standard
)

# Restore bin fields (start, end)
bin_template <- ACE::objectsampletotemplate(copy_numbers_segmented, index = 1)
call_table <- cnv_calls$calledtemplate
call_table$start <- bin_template$start[call_table$bin]
call_table$end <- bin_template$end[call_table$bin]
call_table$segments <- bin_template$segments[call_table$bin]

write.table(
  call_table,
  file.path(output_dir, "CNV_calls.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

ggplot2::ggsave(
  file.path(output_dir, "copy_number.pdf"),
  cnv_calls$calledplot,
  width = 14,
  height = 5
)

ggplot2::ggsave(
  file.path(output_dir, "cellularity_error.pdf"),
  ace_model$errorplot,
  width = 6,
  height = 4
)

message("Done. ACE outputs written to: ", normalizePath(output_dir))