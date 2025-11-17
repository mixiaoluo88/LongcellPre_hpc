# internal helper: normalize chromosome naming to match BAM seqlevels without altering coordinates or gene sets
normalize_chr_names <- function(gene_bed, bam_path) {
  gb <- gene_bed
  # Safely inspect BAM header seqlevels
  bamFile <- Rsamtools::BamFile(bam_path)
  seqs <- GenomeInfoDb::seqlevels(bamFile)
  try(Rsamtools::close(bamFile), silent = TRUE)

  has_chr_bam <- any(grepl("^chr", seqs))
  has_chr_bed <- any(grepl("^chr", gb$chr))

  if (has_chr_bam && !has_chr_bed) {
    # add 'chr' prefix to plain numeric/alpha names; normalize M/MT to chrM
    gb$chr <- ifelse(gb$chr %in% c("M","MT","chrM"), "chrM",
                     ifelse(grepl("^chr", gb$chr), gb$chr, paste0("chr", gb$chr)))
  } else if (!has_chr_bam && has_chr_bed) {
    # remove 'chr' prefix; normalize M/chrM to MT
    gb$chr <- sub("^chr", "", gb$chr)
    gb$chr[gb$chr %in% c("M","chrM")] <- "MT"
  }
  return(gb)
}
