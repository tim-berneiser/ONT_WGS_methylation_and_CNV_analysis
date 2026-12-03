# Create and cache only the raw/smoothed BSseq input used by Figure 5.
# ---- Libraries ----
library(data.table)
library(bsseq)
library(qs2)
library(parallelly)
library(BiocParallel)

# ---- Options ----
bed_dir <- "/path/to/project/data/processed/validation_run/inputs/bed_files"
output_dir <- "/path/to/project/data/processed/validation_run/bsseq"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

ncores <- max(1L, parallelly::availableCores() - 2L)
setDTthreads(ncores)

bsseq_file <- file.path(output_dir, "bsseq.qs")
smooth_file <- file.path(output_dir, "bsseq_smoothed.qs")

# Discover BEDs by filename
bed_files <- sort(list.files(bed_dir, pattern = "_cpg_probability[.]bed$", full.names = TRUE))
samples <- data.table(ID = sub("_cpg_probability[.]bed$", "", basename(bed_files)), bed_file = bed_files)
manifest <- fread("/path/to/project/data/processed/validation_run/analysis_manifest.tsv", select = c("pat_id", "group"))
samples[, Group := manifest$group[match(ID, manifest$pat_id)]]

# ---- Create + save the raw BSseq object ----
sample_objects <- lapply(seq_len(nrow(samples)), function(i) {
    x <- fread(samples$bed_file[i], select = c("chrom", "start", "n_reads", "n_methylated_bases_count"))
    setnames(x, c("chrom", "start", "n_reads", "n_methylated_bases_count"),
            c("chr", "pos", "N", "X"))
    x <- x[grepl("^chr[0-9]+$", chr), .(chr, pos, N, X)]

    bsseq::BSseq(
        chr = x$chr, pos = x$pos + 1L, M = matrix(x$X, ncol = 1L), Cov = matrix(x$N, ncol = 1L),
        sampleNames = samples$ID[i],
        pData = DataFrame(pat_id = samples$ID[i], sample_type = samples$Group[i],
                          row.names = samples$ID[i])
    )
})

# Align samples
bsseq_obj <- bsseq::combineList(sample_objects)
rm(sample_objects)
bsseq_obj <- sort(bsseq_obj)
qs_save(bsseq_obj, bsseq_file)
fwrite(samples[, .(ID, Group, bed_file)], file.path(output_dir, "samples.tsv"), sep = "\t")
rm(bsseq_obj)
gc()

# ---- Smooth + save ----
bsseq_obj <- qs_read(bsseq_file)
bsseq_smooth <- BSmooth(
    bsseq_obj, ns = 70, h = 1000, maxGap = 1e8, keep.se = FALSE,
    BPPARAM = MulticoreParam(workers = ncores, progressbar = TRUE)
)
qs_save(bsseq_smooth, smooth_file)
rm(bsseq_obj, bsseq_smooth)
gc()