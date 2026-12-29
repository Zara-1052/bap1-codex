# 25_assays/section_25b_assay_counts.R
# Which molecules support a Hox or class-share estimate in each assay?
# Unit: an autosomal paired fragment in a registered library.
# Inputs: 20b two-mate fragments in BAP1_PAIR_DIR, retained public
# fragments, 22d library key and 25a class, overlay and Hox assignments.
# Outputs: tables/counts/ by library and counting rule. The primary
# estimate uses both mates and either read-1 orientation.
# Working directory: research/R
# Rscript 25_assays/section_25b_assay_counts.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
out <- "25_assays/tables"
dest <- file.path(out,"counts")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
regions <- fread(file.path(out,"hox_clusters.tsv"))
masks <- lapply(mouse_autosomes,function(chr) readRDS(file.path(out,"masks",paste0(chr,".rds"))))
libraries <- fread("22_ubiquitin/tables/library_key.tsv",na.strings="NA")
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(focus)) libraries <- libraries[library %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(libraries)>0L)
print(libraries[, .N,by=.(stage,mark,input)])

# 25b.1  Give each unique high-quality endpoint one vote ----
# The original overlay proportions included hits on unreadable bins.
# Save the full 8 by 4 count table to make the change to readable-only
# numerators explicit. A fragment on the rightmost edge of a Hox span
# can have a midpoint outside the span but inside the last touched bin.
count_support <- function(d,mask,region,quality) {
  use <- which(quality>=30L)
  left <- d$left[use]
  span <- d$span[use]
  # Input is ordered by left and span on this chromosome. Collapse
  # endpoints only inside the selected route and after filtering.
  unique <- if (length(use)) c(TRUE,diff(left)!=0L | diff(span)!=0L) else logical()
  midpoint <- left+span%/%2L
  position <- midpoint%/%50L+1L
  if (any(position>length(mask))) {
    print(d[use[which(position>length(mask))[1L]]])
    stop("Fragment outside chromosome")
  }
  label <- as.integer(mask[position])
  code <- label%%32L
  raw <- tabulate(code+1L,nbins=32L)
  collapsed <- tabulate(code[unique]+1L,nbins=32L)
  span_count <- gene_count <- exact_count <- numeric(4L)
  if (nrow(region)) {
    stopifnot(nrow(region)==1L)
    cluster <- match(region$cluster,letters[1:4])
    span_count[cluster] <- sum(unique & bitwAnd(label,32L)>0L)
    gene_count[cluster] <- sum(unique & bitwAnd(label,64L)>0L)
    exact_count[cluster] <- sum(unique & code<28L & midpoint>=region$start10 & midpoint<region$end10)
  }
  c(n_raw=nrow(d),n_mapq30=length(use),n_unique=sum(unique),raw,collapsed,span_count,gene_count,exact_count)
}
codes <- paste(rep(class_names,each=4L),rep(overlay_names,8L),sep="__")
fields <- c("n_raw","n_mapq30","n_unique",paste0("dup_",codes),codes,paste0("hoxspan_",letters[1:4]),
            paste0("hoxgene_",letters[1:4]),paste0("exact_",letters[1:4]))

# 25b.2  Test both directions and the original sign error separately ----
# Never infer the sign of TLEN from strand. Record the cases where they
# differ. Use read-1 quality for the historical Opus file, minimum mate
# quality for the two-mate analysis and its forward/reverse split.
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i]
  cat(format(Sys.time()),sample$library,"\n")
  local <- sample$input=="lab_bam"
  if (local) {
    path <- file.path(pairs,paste0(sample$library,".parquet"))
    records <- as.data.table(read_parquet(path))
    stopifnot(all(records$mapq<=records$q1),all(records$span>0L))
    setorder(records,ch,left,span)
  } else records <- library_fragments(sample,work,pair_dir="")
  rows <- split(seq_len(nrow(records)),records$ch)
  limits <- data.table(library=sample$library,fragments=nrow(records),max_span=max(records$span),
        frac_gt_500=mean(records$span>500L),min_span=min(records$span),chroms=uniqueN(records$ch),
        mapq_max=max(records$mapq),frac_mapq30=mean(records$mapq>=30L))
  results <- polarity <- list()
  for (j in 1:19) {
    chr <- mouse_autosomes[j]
    d <- records[rows[[as.character(j)]]]
    reg <- regions[chrom==chr]
    mask <- masks[[j]]
    routes <- list(full=count_support(d,mask,reg,d$mapq))
    if (local) {
      read1 <- d[span<65535L]
      routes$read1 <- count_support(read1,mask,reg,read1$q1)
      positive <- read1[tlen_pos==1L]
      routes$historical <- count_support(positive,mask,reg,positive$q1)
      forward <- d[fwd_r1==1L]
      reverse <- d[fwd_r1==0L]
      routes$forward <- count_support(forward,mask,reg,forward$mapq)
      routes$reverse <- count_support(reverse,mask,reg,reverse$mapq)
      polarity[[chr]] <- data.table(chrom=chr,proper=nrow(d),forward=nrow(forward),
          positive=nrow(positive),positive_forward=sum(positive$fwd_r1==1L),
          disagree=sum(d$fwd_r1!=d$tlen_pos))
    }
    values <- do.call(rbind,routes)
    colnames(values) <- fields
    results[[chr]] <- cbind(chrom=chr,version=names(routes),as.data.table(values))
  }
  by_chromosome <- rbindlist(results)
  totals <- by_chromosome[,lapply(.SD,sum),by=version,.SDcols=fields]
  totals[,readable_total:=rowSums(.SD),.SDcols=codes[1:28]]
  totals[,hoxspan:=rowSums(.SD),.SDcols=paste0("hoxspan_",letters[1:4])]
  totals[,hoxgene:=rowSums(.SD),.SDcols=paste0("hoxgene_",letters[1:4])]
  totals[,n_hox:=rowSums(.SD),.SDcols=paste0("exact_",letters[1:4])]
  stopifnot(all(rowSums(totals[,..codes])==totals$n_unique))
  print(totals[,.(version,n_raw,n_unique,readable_total,hoxspan,hoxgene,n_hox)])
  saveRDS(list(sample=sample,totals=totals,chromosomes=by_chromosome,
               limits=limits,polarity=rbindlist(polarity)),
          file.path(dest,paste0(sample$library,".rds")))
  rm(records,rows,results)
  gc()
}
cat("Saved paired class, orientation and Hox measurements in",dest,"\n")
