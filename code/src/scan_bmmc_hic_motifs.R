#!/usr/bin/env Rscript
# Independent HOCOMOCO v12 motifs in lifted Javierre 2016 pCHi-C distal fragments.
suppressPackageStartupMessages({
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(Biostrings)
  library(GenomicRanges)
  library(TFBSTools)
  library(motifmatchr)
})
args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args) >= 1) args[[1]] else "result/bmmc_differential_case"
motif_file <- if (length(args) >= 2) args[[2]] else "hocomoco12_panel_motifs.tsv"
motifs <- read.delim(file.path(root, motif_file), check.names=FALSE)
pfms <- lapply(split(motifs, motifs$tf), function(x) {
  m <- t(as.matrix(x[, c("A", "C", "G", "T")]))
  rownames(m) <- c("A", "C", "G", "T")
  PFMatrix(ID=x$motif_id[1], name=x$tf[1], profileMatrix=round(m*10000))
})
pfms <- do.call(PFMatrixList, pfms)
scan <- function(input, output, id_col, p_cutoff, bed_start=FALSE) {
  intervals <- read.delim(file.path(root, input), check.names=FALSE)
  gr <- GRanges(seqnames=intervals$chr,
                ranges=IRanges(start=intervals$start + as.integer(bed_start), end=intervals$end))
  seqs <- getSeq(BSgenome.Hsapiens.UCSC.hg38, gr)
  names(seqs) <- intervals[[id_col]]
  hits <- matchMotifs(pfms, seqs, out="matches", p.cutoff=p_cutoff)
  mat <- as.matrix(motifMatches(hits))
  stopifnot(nrow(mat)==nrow(intervals), ncol(mat)==length(pfms))
  rows <- which(mat, arr.ind=TRUE)
  result <- data.frame(id=intervals[[id_col]][rows[,1]],
                       tf=names(pfms)[rows[,2]],
                       motif_id=vapply(pfms, ID, character(1))[rows[,2]])
  names(result)[1] <- id_col
  write.table(result, file.path(root, output), sep="\t", quote=FALSE, row.names=FALSE)
  cat(input, "intervals", nrow(intervals), "motifs", length(pfms),
      "interval-TF hits", nrow(result), "\n")
}
if (length(args) >= 1) {
  cutoffs <- c(1e-5)
} else {
  cutoffs <- c(1e-4, 1e-5)
}
for (cutoff in cutoffs) {
  label <- if (cutoff == 1e-4) "p1e4" else "p1e5"
  if (length(args) == 0) {
    scan("hic_unique_fragments_hg38.tsv", paste0("hic_fragment_motif_hits_",label,".tsv"),
         "fragment_id", p_cutoff=cutoff)
  }
  scan("hic_heldout_unique_peaks.tsv", paste0("hic_heldout_peak_motif_hits_",label,".tsv"),
       "peak_id", p_cutoff=cutoff, bed_start=TRUE)
}
