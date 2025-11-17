#' @title extractReadSeq
#' @description extract the sequence from the parent sequence given the coordinates.
#' @param seq The string of the parent sequence
#' @param start,end The start and the end position of the parent sequence in the genome
#' @param exon_bins A matrix with two columns, each row is a bin and each element represents the start and end position of the bin.
#' @return A string of the extracted sequence.
extractReadSeq = function(seq,start,end,exon_bins){
  coord = exon_bins-start+1

  if(sum(coord > end) > 0){
    stop("The parent read is not long enough to be exatracted given the coordinates.")
  }
  read = sapply(1:nrow(coord),function(i){
    start = coord[i,1]
    end = coord[i,2]

    exon = seq[start:end]
    return(exon)
  })
  read = do.call(xscat,read)
  return(read)
}


#' @title extractSeq
#' @description extract the sequence from the genome given the splicing sites.
#' @param genome The name of the genome, will be used to retrieve the genome object from BSgenome.
#' @param chr The chromosome index of the sequence to be extracted.
#' @param isoforms A string vector to indicate the isoforms.
#' @param strand The strand of the sequence to be extracted.
#' @param split The character to seperate the exons in the isoform string.
#' @param sep The character to seperate the start and end position of an exon in the isoform string.
#' @importFrom BSgenome getSeq
#' @importFrom Biostrings DNAStringSet
#' @return A string of the extracted sequence.
extractSeq = function(genome,chr,isoforms,strand,split = "|",sep = ","){
  exons_list = lapply(isoforms,function(x){
    bins = read2bins(x,split,sep)
  })

  sides = do.call(rbind,exons_list)
  start = min(sides[,1])
  end = max(sides[,2])

  whole_seq = BSgenome::getSeq(genome,chr,start = start,end = end,strand = "+")

  reads = lapply(exons_list,function(x){
    read = extractReadSeq(whole_seq,start,end,x)
    return(read)
  })

  reads = DNAStringSet(unlist(reads))
  if(strand == "-"){
    reads = Biostrings::reverseComplement(reads)
  }
  return(reads)
}

#' @title isoformCount2ReadsForGene
#' @description Transform the isoform quantification into corresponding read sequences for a gene.
#' @param mat The dataframe which records the isoform quantification, should have at least two columns, including
#' the isoform and the count of the isoform, there can also be other columns about the meta data, which would be saved
#' in the read name.
#' @inheritParams extractSeq
#' @param isoform_col The name of the column which records the isoforms
#' @param count_col The name of the column which records the read count
#' @param name_col The name of the columns which record the meta information of each read. The information from those columns would be saved in the read name.
#' @param quality Currently the quality for the UMI-collapsed reads are all set to the highest as '~'.
#' @importFrom dplyr filter_at across everything cur_column
#' @importFrom ShortRead ShortReadQ
#' @importFrom Biostrings BStringSet
#' @return A ShortReadQ object storing the fastq file.
isoformCount2ReadsForGene = function(mat,genome,chr,strand,
                                     isoform_col = "isoform",count_col = "count",name_col = c("cell","gene","polyA"),
                                     quality = "~",...){
  mat = as.data.frame(mat) %>% # mutate_at(count_col,~ifelse(. > 1, ., rbinom(nrow(mat), size = 1, prob = .))) %>%
    filter_at(count_col,~. > 0)

  qname = as.data.frame(mat[,name_col,drop = FALSE])
  qname = qname %>% mutate(across(everything(), ~ paste0(cur_column(), "=", .)))
  qname = do.call(paste, c(qname,sep = "|"))

  seq = extractSeq(genome,chr,unlist(mat[,isoform_col]),strand,...)

  seq_len = seq@ranges@width
  qual = paste(rep(quality,50000),collapse = "")
  read_qual = sapply(seq_len,function(x){
    return(substr(qual,1,x))
  })


  count = unlist(round(mat[,count_col]))

  qname = rep(qname,count)
  qname = paste(qname,1:length(qname),sep = "_")

  seq = rep(seq,count)

  read_qual = rep(read_qual,count)

  qname = BStringSet(qname)
  read_qual = BStringSet(read_qual)
  fastq = ShortReadQ(sread = seq, quality = read_qual, id = qname)

  return(fastq)
}


#' @title isoformCount2Reads
#' @description Transform the isoform quantification into corresponding read sequences for multiple genes.
#' @inheritParams isoformCount2ReadsForGene
#' @param gene_bed The gene bed annotation
#' @param filename The name of the output fastq file
#' @param gene_col,chr_col,strand_col The name of the column which stores the gene name/chromosome/gene strand.
#' @importFrom dplyr filter_at
#' @importFrom ShortRead writeFastq append
#' @return A ShortReadQ object storing the fastq file.
#' @export
isoformCount2Reads = function(mat,genome,gene_bed,filename,
                        gene_col = "gene",
                        chr_col = "chr",strand_col = "strand",
                        isoform_col = "isoform",count_col = "count",
                        name_col = c("cell","gene","polyA"),
                        quality = "~",...){
  gene_uniq = unique(unlist(mat[,gene_col]))

  reads = future_lapply(gene_uniq,function(x){
    sub_mat = mat %>% filter_at(gene_col,~. == x)

    sub_bed = gene_bed %>% filter_at(gene_col,~. ==x)

    chr = unique(unlist(sub_bed[,chr_col]))
    strand = unique(unlist(sub_bed[,strand_col]))

    if (chr %in% names(genome)){
      gene_reads = isoformCount2ReadsForGene(sub_mat,genome,chr,strand,
                                             isoform_col = isoform_col,count_col = count_col,
                                             name_col = name_col,
                                             quality = quality,...)
    }
    else{
      gene_reads = NULL
    }

    return(gene_reads)
  },future.seed=TRUE)

  reads <- Filter(Negate(is.null), reads)
  reads = Reduce("append",reads)
  writeFastq(reads, filename, compress = TRUE)
  return(reads)
}

#' @title isoformCount2Reads_stream
#' @description Streamingly transform isoform quantification into FASTQ without materializing all reads in memory.
#' @details This keeps the same processing logic and output format as isoformCount2Reads, but writes per gene to reduce memory peak.
#' @inheritParams isoformCount2Reads
#' @param split The character to seperate the exons in the isoform string.
#' @param sep The character to seperate the start and end position of an exon in the isoform string.
#' @return Invisibly returns NULL; writes FASTQ to `filename`.
#' @importFrom dplyr filter_at mutate across everything cur_column
#' @export
isoformCount2Reads_stream = function(mat,genome,gene_bed,filename,
                        gene_col = "gene",
                        chr_col = "chr",strand_col = "strand",
                        isoform_col = "isoform",count_col = "count",
                        name_col = c("cell","gene","polyA"),
                        quality = "~", split = "|", sep = ",",
                        cores = 1, ...){
  gene_uniq = unique(unlist(mat[,gene_col]))
  cores <- coreDetect(cores)

  # 若可并行：每个基因写入独立临时gz，再按基因顺序拼接，避免内存峰值同时保留并行速度
  can_parallel <- (cores > 1L && length(gene_uniq) > 1L)
  if (can_parallel){
    tmp_dir <- file.path(dirname(filename), ".UMI_collapsed_tmp")
    dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)

    write_one_gene <- function(g, idx){
      sub_mat = mat %>% filter_at(gene_col,~. == g)
      if(nrow(sub_mat) == 0) return(NA_character_)
      sub_bed = gene_bed %>% filter_at(gene_col,~. == g)
      if(nrow(sub_bed) == 0) return(NA_character_)
      chr = unique(unlist(sub_bed[,chr_col])); strand = unique(unlist(sub_bed[,strand_col]))
      if (!(chr %in% names(genome))) return(NA_character_)

      sub_mat_pos = as.data.frame(sub_mat) %>% filter_at(count_col, ~ . > 0)
      if(nrow(sub_mat_pos) == 0) return(NA_character_)

      qname_df = as.data.frame(sub_mat_pos[,name_col,drop = FALSE])
      qname_df = qname_df %>% mutate(across(everything(), ~ paste0(cur_column(), "=", .)))
      qprefix = do.call(paste, c(qname_df,sep = "|"))

      seq_set = extractSeq(genome, chr, unlist(sub_mat_pos[,isoform_col]), strand, split = split, sep = sep)
      seq_len = seq_set@ranges@width
      max_len = if(length(seq_len) > 0) max(seq_len) else 0
      qual_long = if(max_len > 0) paste(rep(quality, max_len), collapse = "") else ""
      counts = as.integer(round(unlist(sub_mat_pos[,count_col])))

      safe_g <- make.names(as.character(g), allow_ = TRUE)
      tf <- file.path(tmp_dir, sprintf("%06d_%s.fq.gz", idx, safe_g))
      con <- gzfile(tf, open = "wt", compression = 1)
      on.exit(close(con), add = TRUE)

      local_idx <- 0
      for(i in seq_along(counts)){
        cnt = counts[i]
        if(is.na(cnt) || cnt <= 0) next
        id_base = qprefix[i]
        seq_str = as.character(seq_set[i])
        qlen = seq_len[i]
        qual_str = substr(qual_long, 1, qlen)
        for(k in 1:cnt){
          local_idx <- local_idx + 1
          id_line = paste0("@", id_base, "_", local_idx)
          writeLines(c(id_line, seq_str, "+", qual_str), con)
        }
      }
      return(tf)
    }

    files <- future_lapply(seq_along(gene_uniq), function(i){
      g <- gene_uniq[i]
      # 标记外层并行，避免内部再并行
      old_opt <- getOption("LongcellPre.outer_parallel", NULL)
      options(LongcellPre.outer_parallel = TRUE)
      on.exit({
        if (is.null(old_opt)) options(LongcellPre.outer_parallel = NULL) else options(LongcellPre.outer_parallel = old_opt)
      }, add = TRUE)
      write_one_gene(g, i)
    }, future.seed = TRUE)

    files <- Filter(function(x) !is.na(x) && file.exists(x), unlist(files))

    if (file.exists(filename)) file.remove(filename)
    file.create(filename)
    # 按字典序（即按基因输入顺序的前缀编号）拼接，保持输出顺序一致
    files <- sort(files)
    invisible(vapply(files, function(f){ file.append(filename, f) }, logical(1)))
    unlink(tmp_dir, recursive = TRUE, force = TRUE)
    return(invisible(NULL))
  }

  # 否则串行单文件流式写入
  con <- gzfile(filename, open = "wt", compression = 1)
  on.exit(close(con), add = TRUE)
  for(x in gene_uniq){
    local_idx <- 0
    sub_mat = mat %>% filter_at(gene_col,~. == x)
    if(nrow(sub_mat) == 0) next
    sub_bed = gene_bed %>% filter_at(gene_col,~. == x)
    if(nrow(sub_bed) == 0) next
    chr = unique(unlist(sub_bed[,chr_col])); strand = unique(unlist(sub_bed[,strand_col]))
    if (!(chr %in% names(genome))) next

    sub_mat_pos = as.data.frame(sub_mat) %>% filter_at(count_col, ~ . > 0)
    if(nrow(sub_mat_pos) == 0) next

    qname_df = as.data.frame(sub_mat_pos[,name_col,drop = FALSE])
    qname_df = qname_df %>% mutate(across(everything(), ~ paste0(cur_column(), "=", .)))
    qprefix = do.call(paste, c(qname_df,sep = "|"))

    seq_set = extractSeq(genome, chr, unlist(sub_mat_pos[,isoform_col]), strand, split = split, sep = sep)
    seq_len = seq_set@ranges@width
    max_len = if(length(seq_len) > 0) max(seq_len) else 0
    qual_long = if(max_len > 0) paste(rep(quality, max_len), collapse = "") else ""

    counts = as.integer(round(unlist(sub_mat_pos[,count_col])))
    for(i in seq_along(counts)){
      cnt = counts[i]
      if(is.na(cnt) || cnt <= 0) next
      id_base = qprefix[i]
      seq_str = as.character(seq_set[i])
      qlen = seq_len[i]
      qual_str = substr(qual_long, 1, qlen)
      for(k in 1:cnt){
        local_idx <- local_idx + 1
        id_line = paste0("@", id_base, "_", local_idx)
        writeLines(c(id_line, seq_str, "+", qual_str), con)
      }
    }
  }
  invisible(NULL)
}

#' @title collectFastqQnames
#' @description Collect read IDs from a FASTQ (gz) file in a memory-safe streaming manner.
#' @param fq_path Path to the FASTQ.gz file
#' @param chunk Number of reads per chunk to stream
#' @return A character vector of qnames without the leading '@'
#' @export
collectFastqQnames = function(fq_path, chunk = 100000){
  if (!requireNamespace("ShortRead", quietly = TRUE)){
    stop("ShortRead package is required to parse FASTQ files.")
  }
  streamer <- ShortRead::FastqStreamer(fq_path, n = chunk)
  on.exit(close(streamer), add = TRUE)
  out <- character(0)
  repeat{
    fq <- ShortRead::yield(streamer)
    if (length(fq) == 0) break
    ids <- as.character(ShortRead::id(fq))
    out <- c(out, ids)
  }
  return(out)
}

#' @title writeReadsAnnotCSV_stream
#' @description Stream parse FASTQ.gz and write qname + annot(cell) to CSV incrementally to avoid large memory.
#' @param fq_path Path to the FASTQ.gz file
#' @param csv_path Path to the output CSV file
#' @param chunk Number of reads per chunk to stream
#' @keywords internal
writeReadsAnnotCSV_stream = function(fq_path, csv_path, chunk = 100000){
  if (!requireNamespace("ShortRead", quietly = TRUE)){
    stop("ShortRead package is required to parse FASTQ files.")
  }
  if (file.exists(csv_path)) file.remove(csv_path)
  streamer <- ShortRead::FastqStreamer(fq_path, n = chunk)
  on.exit(close(streamer), add = TRUE)
  first <- TRUE
  repeat{
    fq <- ShortRead::yield(streamer)
    if (length(fq) == 0) break
    qname <- as.character(ShortRead::id(fq))
    annot <- extractAnnotFromQname(qname, "cell")
    df <- data.frame(qname = qname, annot = annot, stringsAsFactors = FALSE)
    write.table(df, file = csv_path, sep = ",", quote = FALSE, row.names = FALSE, col.names = first, append = !first)
    if (first) first <- FALSE
  }
  invisible(NULL)
}

#' @title extractAnnotFromQname
#' @description Extract the annotation for each read from the read name.
#' @param qname A vector of string which stores the read name.
#' @param annot The prefix of the annotation to be extracted
#' @importFrom stringr str_extract
#' @return A vector of string which stores the annotations.
extractAnnotFromQname = function(qname,annot = "cell"){
  regrex = paste(c("(?<=",annot,"=)[^|]+"),collapse = "")
  out = str_extract(qname, regrex)
  return(out)
}
