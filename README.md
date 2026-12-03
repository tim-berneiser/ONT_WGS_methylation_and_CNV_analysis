# Methylation and copy-number analysis in myelofibrosis

## Figures and tables

- Main figures [1](figures/fig_1/fig_1_plots.ipynb), [2](figures/fig_2/fig_2_plots.ipynb), [3](figures/fig_3/fig_3_plots.ipynb), [4](figures/fig_4/fig_4_plots.ipynb), [5](figures/fig_5/fig_5_plots.ipynb)
- Supplementary figures [1](figures/supp_fig_1/supp_fig_1_plots.ipynb), [2](figures/supp_fig_2/supp_fig_2_plots.ipynb), [3](figures/supp_fig_3/supp_fig_3_plots.ipynb), [4](figures/supp_fig_4/supp_fig_4_plots.ipynb), [5](figures/supp_fig_5/supp_fig_5_plots.ipynb), [6](figures/supp_fig_6/supp_fig_6_plots.ipynb)
- [Tables 1–5](tables/paper_tables.ipynb)

## Analysis files

### Sequencing

- [FAST5 to POD5](sequencing/fast5_to_pod_conversion.sh) · [Batch launcher](sequencing/fast5_to_pod_conversion_batch.sh)
- [Dorado basecalling](sequencing/ont_call.sh) · [MPN batch launcher](sequencing/ont_call_batch.sh) · [Control batch launcher](sequencing/ont_call_hc_batch.sh)
- [Coverage](sequencing/get_coverage.sh)
- [Read lengths](sequencing/get_read_lengths.sh)

### CpG methylation

- [CpG aggregation](methylation/meth_probability.py) · [Extraction batch launcher](methylation/meth_probability_batch.sh)
- [Annotate BEDs](methylation/annotate_beds.sh)
- [Create BSseq object](methylation/bsseq_creation.R)

### Copy-number analysis

- [QDNAseq and ACE](cnv/calculate_cnvs_ace_1000kbp.R) · [Batch launcher](cnv/calculate_cnvs_ace_1000kbp_batch.sh)
- [Summarize CNVs](cnv/summarize_ace_cnvs.py)
- [CNV downsampling](cnv/sensitivity/run_cnv_downsampling_task.py) · [Batch launcher](cnv/sensitivity/run_cnv_downsampling_batch.sh)
- [Summarize recovery](cnv/sensitivity/summarize_cnv_downsampling.py)

### Methylation clustering

- [Prepare CpG matrix](clustering/01_prepare_cpg_rskc_input.py) · [Batch launcher](clustering/01_prepare_cpg_rskc_input_batch.sh)
- [Consensus clustering](clustering/02_rskc_cpg_consensus_clustering.py) · [Batch launcher](clustering/02_rskc_cpg_consensus_clustering_batch.sh)
- [Relabel clusters (optional)](clustering/03a_optional_relabel_clusters.ipynb)
- [Annotate positive-weight CpGs](clustering/04_annotate_positive_cpgs.ipynb)

### Differential methylation

- Healthy controls vs. MF — [Prepare input](differential_methylation/fig3_metilene.py) · [Run metilene](differential_methylation/run_fig3_metilene.sh)
- Cluster 1 vs. clusters 2 and 3 — [Prepare input](differential_methylation/fig5_metilene.py) · [Run metilene](differential_methylation/run_fig5_metilene.sh)

### RNA sequencing

- [STAR alignment](rna/align_bams.sh) · [Batch launcher](rna/align_bams_batch.sh)
- [featureCounts](rna/make_featurecounts.sh)
