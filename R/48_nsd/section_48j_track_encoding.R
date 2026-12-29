# 48_nsd/section_48j_track_encoding.R
# Do the merged cortical scores preserve individual read fractions?
# Unit: a single mm9 base, one group-level BigWig entry or an absent call.
# Inputs: 48i two merged CG tracks and 46d full chromosome mm9 CpG lists.
# Outputs: 48_nsd/codes/*rds, tables/{encoding,distribution,audit,support_codes}.tsv
# Working directory: research/R
# Rscript 48_nsd/section_48j_track_encoding.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("shared/precision.R")
source("shared/geo_records.R")
source("shared/older_dyads.R")
tables <- "48_nsd/tables"
out <- "48_nsd/codes"
dir.create(out,showWarnings=FALSE)
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/inside_genes")
files <- read.delim(file.path(tables,"nsd_cg_download.tsv"))
chromosomes <- read.delim("46_ring_dna/tables/mm9_sites.tsv")
groups <- c("ncwt","ncko")
auto <- paste0("chr",1:19)
contigs <- c(auto,"chrX","chrY")
missing_code <- 255L
workers <- min(2L,as.integer(Sys.getenv("BAP1_WORKERS","2")))
data.table::setDTthreads(1L)

# 1. The low positive chr19 scores suggest three distinct thirds.
# Test an explicit encoding model. Each contributing sample supplies
# zero or a positive value near one. Zero alone cannot distinguish
# one contributing sample from two or three.
possible_scores <- function(observed,group) {
  stopifnot(length(observed)==17,observed[1]==0)
  constants <- setNames(3*observed[2:4],letters[1:3])
  stopifnot(all(constants>.98 & constants<1))
  print(constants)
  rows <- list(data.frame(positive="none",contributors=0L,expected=0,unscaled=0))
  for (n in 1:3) for (positive in seq_len(n)) {
    combinations <- combn(names(constants),positive,simplify=FALSE)
    for (labels in combinations) {
      rows[[length(rows)+1L]] <- data.frame(positive=paste0(labels,collapse=""),
         contributors=n,expected=sum(constants[labels])/n,unscaled=positive/n)
    }
  }
  levels <- bind_rows(rows) %>% arrange(expected)
  levels$code <- seq_len(nrow(levels))-1L
  levels$observed <- observed
  levels$group <- group
  levels$residual <- observed-levels$expected
  stopifnot(min(diff(levels$expected))>2e-7,max(abs(levels$residual))<1e-7)
  levels
}

# 2. A stored base must be exactly one of the chr19 values. Use
# separate routines to read the list of intervals and a dense vector.
# Gaps are code 255 and a recorded zero is code 0 throughout.
audit_track <- function(group) {
  row <- files[grepl(paste0("_",group,"_"),files$file), ]
  path <- file.path(folder,row$file)
  stopifnot(nrow(row)==1L,row$bytes==file.size(path),file_sha(path)==row$sha256)
  bw <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(bw$close())
  sizes <- unlist(reticulate::py_to_r(bw$chroms()))
  header <- reticulate::py_to_r(bw$header())
  stopifnot(setequal(names(sizes),contigs))
  observed <- sort(unique(read_bigwig(path,"chr19")$value))
  legend <- possible_scores(observed,group)
  print(legend)
  metrics <- counts <- list()
  for (chr in contigs) {
    z <- read_bigwig(path,chr)
    pos <- z$start
    stopifnot(all(z$end-pos==1L),min(pos)>=0L,max(pos)<sizes[chr],all(diff(pos)>0L))
    code <- match(z$value,observed)-1L
    if (anyNA(code)) stop(group," ",chr," unexpected value at ",pos[which(is.na(code))[1]])
    totals <- tabulate(code+1L,nbins=nrow(legend))
    counts[[chr]] <- data.frame(chrom=chr,group,code=legend$code,bases=totals,
                       scope=if (chr %in% auto) "autosome" else chr)
    qc <- data.frame(chrom=chr,group,length=unname(sizes[chr]),bases=length(pos),
        signal=sum(z$value),zeros=totals[1],states=sum(totals>0))

    # 3. The forward and reverse strand positions of the same dyad
    # are consecutive in the ordered mm9 target, even at contiguous CGs.
    if (chr %in% auto) {
      cg <- read_dyad_map(chr)$mm9
      info <- chromosomes[chromosomes$chrom==chr, ]
      stopifnot(length(cg)==info$cgs,sizes[chr]==info$length)
      target <- as.vector(rbind(cg,cg+1L))
      j <- match(pos,target)
      if (anyNA(j)) stop(group," ",chr," non-CG position ",pos[which(is.na(j))[1]])
      encoded <- rep(missing_code,length(target))
      encoded[j] <- code
      for (offset in c(length(cg)%/%2L,length(cg)%/%3L)) {
        index <- 2L*offset+1:102
        left <- target[index[1]]
        end <- target[index[102]]+1L
        direct <- array_from_file(bw$values(chr,as.integer(left),as.integer(end),numpy=TRUE))
        dense <- direct[target[index]-left+1L]
        called <- observed[encoded[index]+1L]
        stopifnot(identical(is.na(dense),is.na(called)),all(dense==called,na.rm=TRUE))
      }
      both <- matrix(encoded,ncol=2L,byrow=TRUE,dimnames=list(NULL,c("forward","reverse")))
      seen <- both!=missing_code
      score <- rowSums(seen)
      qc$reference_cpg <- length(cg)
      qc$unobserved <- sum(score==0L)
      qc$single <- sum(score==1L)
      qc$paired <- sum(score==2L)
      qc$forward <- sum(seen[,1])
      qc$reverse <- sum(seen[,2])
      qc$unequal <- sum(score==2L & both[,1]!=both[,2])
      file <- file.path(out,paste0(group,"_",chr,".rds"))
      saveRDS(both,file)
      qc$sha256 <- file_sha(file)
    }
    metrics[[chr]] <- qc
    cat(group,chr,length(pos),"bases,",totals[1],"explicit zeros\n")
  }
  metrics <- bind_rows(metrics)
  stopifnot(sum(metrics$bases)==as.numeric(header$nBasesCovered))
  list(encoding=legend,distribution=bind_rows(counts),audit=metrics)
}
parts <- parallel::mclapply(groups,audit_track,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(groups[bad[1]]," ",parts[[bad[1]]])
audit <- bind_rows(lapply(parts,"[[","audit"))
distribution <- bind_rows(lapply(parts,"[[","distribution"))
scope_counts <- distribution %>% group_by(group,code,scope) %>%
  summarise(n=sum(bases),.groups="drop") %>% tidyr::pivot_wider(names_from=scope,values_from=n)
encoding <- bind_rows(lapply(parts,"[[","encoding")) %>%
  left_join(scope_counts,by=c("group","code"),relationship="one-to-one")
write_precise(encoding,file.path(tables,"encoding.tsv"))
write_precise(distribution,file.path(tables,"distribution.tsv"))
write_precise(audit,file.path(tables,"audit.tsv"))

# 4. Recover the three constants independently from single positives.
# Check the modes again and examine the support of each on chrY,
# where one male is listed per group. This cannot identify a mouse.
summary <- list()
for (g in groups) {
  d <- encoding[encoding$group==g, ]
  singles <- filter(d,contributors==1)
  known <- setNames(singles$observed,singles$positive)
  for (i in which(d$contributors>0)) {
    terms <- strsplit(d$positive[i],"",fixed=TRUE)[[1]]
    stopifnot(abs(sum(known[terms])/d$contributors[i]-d$observed[i])<1e-7)
  }
  for (scope in c("autosome","chrX","chrY")) {
    n <- d[[scope]]
    result <- data.frame(group=g,scope,bases=sum(n),zero=sum(n[d$contributors==0L]),
       score=weighted.mean(d$observed,n),unscaled=weighted.mean(d$unscaled,n),
       pos_single=sum(n[d$contributors==1L]),pos_two=sum(n[d$contributors==2L]),
       pos_three=sum(n[d$contributors==3L]))
    for (k in letters[1:3]) {
      result[[paste0("positive_",k)]] <- sum(n[grepl(k,d$positive,fixed=TRUE)])
      result[[paste0("sole_",k)]] <- sum(n[d$positive==k & d$contributors==1L])
    }
    stopifnot(sum(result[c("zero","pos_single","pos_two","pos_three")])==sum(n))
    summary[[paste(g,scope)]] <- result
  }
}
support <- bind_rows(summary)
print(support)
write_precise(support,file.path(tables,"support_codes.tsv"))
cat("Saved codes, including recorded zeros and missingness, in",out,"\n")
