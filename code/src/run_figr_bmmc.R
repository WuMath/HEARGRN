#!/usr/bin/env Rscript
# Direct FigR 0.1.0 exploratory run on matched BMMC RNA/ATAC training cells.

local_lib <- Sys.getenv("HEARGRN_R_LIB", "")
if (nzchar(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages({
  library(FigR)
  library(Matrix)
  library(GenomicRanges)
  library(SummarizedExperiment)
})
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 1) stop("Usage: Rscript run_figr_bmmc.R <input-folder>")
folder <- args[1]
genes <- readLines(file.path(folder, "genes.txt"))
peaks <- readLines(file.path(folder, "peaks.txt"))
cells <- readLines(file.path(folder, "cells.txt"))
rna <- as(readMM(gzfile(file.path(folder, "rna.mtx.gz"))), "CsparseMatrix")
atac <- as(readMM(gzfile(file.path(folder, "atac.mtx.gz"))), "CsparseMatrix")
canonical <- grepl("^chr([1-9]|1[0-9]|2[0-2]|X|Y)-", peaks)
atac <- atac[canonical, , drop=FALSE]
peaks <- peaks[canonical]
rownames(rna) <- genes
colnames(rna) <- cells
rownames(atac) <- peaks
colnames(atac) <- cells
ann <- read.delim(file.path(folder, "gene_annotations.tsv"), check.names=FALSE)
figr_names <- as.character(FigR::hg38TSSRanges$gene_name)
gene_list <- intersect(ann$gene, figr_names)
cat("FigR TSS-missing genes", paste(setdiff(ann$gene, gene_list), collapse=","), "\n")
peak_tokens <- strsplit(peaks, "-")
ranges <- GRanges(seqnames=vapply(peak_tokens, `[`, character(1), 1),
                  ranges=IRanges(start=as.integer(vapply(peak_tokens, `[`, character(1), 2)),
                                 end=as.integer(vapply(peak_tokens, `[`, character(1), 3))))
names(ranges) <- peaks
atac_se <- SummarizedExperiment(assays=list(counts=atac), rowRanges=ranges)
cat("Cells",length(cells),"peaks",length(peaks),"genes",length(genes),"\n")
cis <- runGenePeakcorr(ATAC.se=atac_se, RNAmat=rna, genome="hg38",
                      geneList=gene_list, windowPadSize=50000,
                      nCores=1, n_bg=100, p.cut=NULL)
write.csv(as.data.frame(cis),file.path(folder,"figr_cis_correlations.csv"),row.names=FALSE)
cat("Cis rows",nrow(cis),"\n")
dorc_genes <- tryCatch(dorcJPlot(cis, cutoff=7, returnGeneList=TRUE), error=function(e) character())
cat("DORC genes",length(dorc_genes),"\n")
if (length(dorc_genes) == 0) {
  writeLines("No DORC genes at official cutoff 7 on the supplied gene panel.",
             file.path(folder,"figr_status.txt"))
  write.csv(data.frame(DORC=character(), Motif=character(), Score=numeric()),
            file.path(folder,"figr_grn.csv"), row.names=FALSE)
  quit(status=0)
}
dorc <- getDORCScores(atac_se,dorcTab=cis,geneList=dorc_genes,nCores=1)
if (nrow(dorc) < 2) {
  writeLines("Fewer than two DORC genes; no FigR GRN score can be fitted on this panel.",
             file.path(folder,"figr_status.txt"))
  write.csv(data.frame(DORC=character(), Motif=character(), Score=numeric()),
            file.path(folder,"figr_grn.csv"), row.names=FALSE)
  quit(status=0)
}
# FigR 0.1.0's Windows doSNOW backend raises `.doSnowGlobals` on this host.
# Keep its exact numerical function body and use foreach's sequential backend.
figr_source <- paste(deparse(FigR::runFigRGRN), collapse="\n")
figr_source <- gsub("%dopar%", "%do%", figr_source, fixed=TRUE)
figr_source <- gsub("cl <- parallel::makeCluster(nCores)", "cl <- NULL", figr_source, fixed=TRUE)
figr_source <- gsub("clusterEvalQ(cl, .libPaths())", "", figr_source, fixed=TRUE)
figr_source <- gsub("doSNOW::registerDoSNOW(cl)", "", figr_source, fixed=TRUE)
figr_sequential <- eval(parse(text=figr_source), envir=environment(FigR::runFigRGRN))
fig <- figr_sequential(ATAC.se=atac_se, dorcTab=cis, genome="hg38",
                       dorcMat=dorc,rnaMat=rna,dorcGenes=dorc_genes,nCores=1,
                       dorcK=min(5, nrow(dorc)-1))
write.csv(as.data.frame(fig),file.path(folder,"figr_grn.csv"),row.names=FALSE)
cat("FigR rows",nrow(fig),"\n")
