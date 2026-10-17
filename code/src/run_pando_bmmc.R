#!/usr/bin/env Rscript
# Direct Pando 1.1.1 run on matched BMMC RNA/ATAC training cells.
# The output is exploratory until method and score mapping are verified.

local_lib <- Sys.getenv("HEARGRN_R_LIB", "")
if (nzchar(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Pando)
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(GenomicRanges)
  library(BSgenome.Hsapiens.UCSC.hg38)
})

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 1) stop("Usage: Rscript run_pando_bmmc.R <input-folder>")
folder <- args[1]
genes <- readLines(file.path(folder, "genes.txt"))
peaks <- readLines(file.path(folder, "peaks.txt"))
cells <- readLines(file.path(folder, "cells.txt"))
rna <- readMM(gzfile(file.path(folder, "rna.mtx.gz")))
atac <- readMM(gzfile(file.path(folder, "atac.mtx.gz")))
rownames(rna) <- genes
colnames(rna) <- cells
rownames(atac) <- peaks
colnames(atac) <- cells
rna <- as(rna, "dgCMatrix")
atac <- as(atac, "dgCMatrix")
ann <- read.delim(file.path(folder, "gene_annotations.tsv"), check.names=FALSE)
ann$type <- "gene"
annotation <- makeGRangesFromDataFrame(ann, keep.extra.columns=TRUE,
                                       seqnames.field="chrom", start.field="start",
                                       end.field="end", strand.field="strand")
annotation$gene_name <- ann$gene
annotation$gene_id <- ann$gene_id
annotation$tx_id <- ann$gene_id
annotation$gene_biotype <- "protein_coding"
seu <- CreateSeuratObject(rna, min.cells=0, min.features=0)
seu[["peaks"]] <- CreateChromatinAssay(atac, sep=c("-", "-"),
                                      annotation=annotation, min.cells=0)
seu <- NormalizeData(seu, assay="RNA", normalization.method="LogNormalize",
                     scale.factor=10000, verbose=FALSE)
seu <- RunTFIDF(seu, assay="peaks", verbose=FALSE)
data(motifs, package="Pando")
data(motif2tf, package="Pando")
tfs <- if (file.exists(file.path(folder, "tfs.txt"))) readLines(file.path(folder, "tfs.txt")) else genes[seq_len(12)]
targets <- if (length(args) >= 2) readLines(args[2]) else
  if (file.exists(file.path(folder, "targets.txt"))) readLines(file.path(folder, "targets.txt")) else genes[13:length(genes)]
targets <- intersect(targets, genes)
mapping <- motif2tf[motif2tf$tf %in% tfs, c("motif", "tf")]
pfm <- motifs[names(motifs) %in% mapping$motif]
cat("Cells", length(cells), "peaks", length(peaks), "motifs", length(pfm), "\n")
if (length(pfm) == 0) {
  writeLines("No Pando motifs matched selected TFs.", file.path(folder,"pando_status.txt"))
  write.csv(data.frame(tf=character(), target=character(), estimate=numeric()),
            file.path(folder,"pando_coefficients.csv"), row.names=FALSE)
  quit(status=0)
}
grn <- initiate_grn(seu, peak_assay="peaks", rna_assay="RNA",
                    exclude_exons=FALSE)
cat("GRN initiated\n")
grn <- find_motifs(grn, pfm=pfm, genome=BSgenome.Hsapiens.UCSC.hg38,
                   motif_tfs=mapping, verbose=TRUE)
cat("Motifs scanned\n")
grn <- infer_grn(grn, genes=targets, method="glmnet", parallel=FALSE,
                 peak_to_gene_method="Signac", upstream=100000,
                 downstream=100000, extend=100000, tf_cor=0,
                 peak_cor=0, verbose=TRUE)
cat("GRN inferred\n")
coefs <- coef(grn)
saveRDS(coefs, file.path(folder, "pando_coefficients.rds"))
write.csv(as.data.frame(coefs), file.path(folder, "pando_coefficients.csv"), row.names=FALSE)
cat("Saved coefficients", nrow(as.data.frame(coefs)), "\n")
