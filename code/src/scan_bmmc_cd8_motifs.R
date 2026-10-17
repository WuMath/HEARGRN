#!/usr/bin/env Rscript
# Identical HOCOMOCO motif rule used by the four development contexts.
suppressPackageStartupMessages({
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(Biostrings)
  library(GenomicRanges)
  library(TFBSTools)
  library(motifmatchr)
})
args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args) > 0) args[[1]] else "result/bmmc_cd8_holdout"
motifs <- read.delim("result/bmmc_differential_case/hocomoco12_panel_motifs.tsv",
                     check.names=FALSE)
pfms <- lapply(split(motifs,motifs$tf),function(x){
  m <- t(as.matrix(x[,c("A","C","G","T")]))
  rownames(m) <- c("A","C","G","T")
  PFMatrix(ID=x$motif_id[1],name=x$tf[1],profileMatrix=round(m*10000))
})
pfms <- do.call(PFMatrixList,pfms)
peaks <- read.delim(file.path(root,"hic_heldout_unique_peaks.tsv"),check.names=FALSE)
gr <- GRanges(seqnames=peaks$chr,
              ranges=IRanges(start=peaks$start+1,end=peaks$end))
seqs <- getSeq(BSgenome.Hsapiens.UCSC.hg38,gr)
hits <- matchMotifs(pfms,seqs,out="matches",p.cutoff=1e-5)
positions <- which(as.matrix(motifMatches(hits)),arr.ind=TRUE)
result <- data.frame(peak_id=peaks$peak_id[positions[,1]],
                     tf=names(pfms)[positions[,2]],
                     motif_id=vapply(pfms,ID,character(1))[positions[,2]])
write.table(result,file.path(root,"hic_heldout_peak_motif_hits_p1e5.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
cat("peaks",nrow(peaks),"TF motif hits",nrow(result),"\n")
