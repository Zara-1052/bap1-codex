# 56_gabel/section_56ga02_reciprocal_profiles.R
# Which measured CG strands can be compared at the same mm10 sequence?
# Unit: an autosomal Gabel CG record mapped to a strand of a lab CpG.
# Inputs: 56ga01 six files and published levels, 46d maps, 53e–f identical words.
# Outputs: 56_gabel/strands/<GSM>.rds, tables/gabel_{files,support}.tsv,
# placement_checks.tsv and first_repeats.tsv.
# Working directory: research/R
# Rscript 56_gabel/section_56ga02_reciprocal_profiles.R

suppressPackageStartupMessages(library(dplyr))
source("56_gabel/mm9_calls.R")
dir.create(gabel_grids,showWarnings=FALSE)
samples <- read.delim(file.path(gabel_tables,"gabel_inputs.tsv"))
workbook <- read.delim(file.path(gabel_tables,"workbook_rates.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
chunk_size <- 800000L
data.table::setDTthreads(1L)
stopifnot(identical(samples$gsm,gabel_ids))
maps <- setNames(lapply(autosomes,gabel_map),autosomes)

# 1. Inspect one negative entry. Its source coordinate names a G,
# one base to the right of the C used for the lookup. A reversed
# chain flips the assigned strand at the destination.
original <- file.path(gabel_directory,samples$name[1])
connection <- gzfile(original,"rt")
example <- read_gabel_rows(readLines(connection,n=20L))
close(connection)
map <- maps[[example$chrom[1]]]
placed <- place_calls(example,map)
print(head(data.frame(example[placed$row,],mm9_C=example$p[placed$row]-1L-(example$base[placed$row]=="G"),
        grid=(placed$index-1L)%%map$size+1L,minus=placed$index>map$size)))

# 2. Count all input lines for the published level check. Retain
# only autosomal, reciprocal and sequence-matched rows on the lab grid.
# The last two normal-tissue sources contain repeated coordinates.
measure_sample <- function(j) {
  file <- samples[j,]
  gsm <- file$gsm
  label <- gabel_labels[j]
  pooled <- file$series=="GSE60062"
  path <- file.path(gabel_directory,file$name)
  stopifnot(file_sha(path)==file$sha256)
  input <- gzfile(path,"rt")
  on.exit(close(input))
  counts <- lapply(maps,function(m) matrix(0L,2L*m$size,3L,dimnames=list(NULL,c("m","n","rows"))))
  qc <- data.frame(gsm,label,chrom=autosomes,reversed=0L,autosomal_rows=0L,retained_rows=0L)
  last <- setNames(rep(-1L,19),autosomes)
  totals <- c(rows=0,m=0,n=0)
  repeated <- NULL
  repeat {
    lines <- readLines(input,n=chunk_size,warn=FALSE)
    if (!length(lines)) break
    x <- read_gabel_rows(lines)
    by_chr <- split(seq_len(nrow(x)),x$chrom)
    for (chr in intersect(names(by_chr),autosomes)) {
      sub <- by_chr[[chr]]
      data <- x[sub,]
      change <- diff(c(last[[chr]],data$p))
      duplicate <- which(change==0L)
      if (length(duplicate) && is.null(repeated)) {
        k <- duplicate[1]
        repeated <- data.frame(gsm,source_row=totals[1]+sub[k],data[k,],row.names=NULL)
      }
      if (any(change<0L) || (length(duplicate) && !pooled)) {
        print(head(data[change<=0L,]))
        stop(gsm," ",chr," unexpected coordinate order")
      }
      last[[chr]] <- tail(data$p,1)
      placement <- place_calls(data,maps[[chr]])
      counts[[chr]] <- add_calls(counts[[chr]],data,placement,pooled)
      k <- match(chr,autosomes)
      qc$autosomal_rows[k] <- qc$autosomal_rows[k]+nrow(data)
      qc$retained_rows[k] <- qc$retained_rows[k]+length(placement$row)
      qc$reversed[k] <- qc$reversed[k]+placement$reversed
    }
    totals <- totals+c(nrow(x),sum(x$m),sum(x$n))
  }

  # 3. For an individual library test its own published proportion.
  # For a normal-tissue summary only the range over four contributors
  # can be tested. Their read assignments are absent from the source.
  expected <- workbook$proportion[workbook$gsm==gsm]
  rate <- totals[["m"]]/totals[["n"]]
  if (pooled) {
    stopifnot(length(expected)==4L,rate>=min(expected)-1e-6,rate<=max(expected)+1e-6)
  } else stopifnot(length(expected)==1L,abs(rate-expected)<.00000051)
  stopifnot(all(qc$autosomal_rows>0L))

  # 4. Inspect positions with more than one contributing row. The
  # downstream methylation fraction uses the total observed depth.
  values <- summaries <- list()
  for (chr in autosomes) {
    size <- maps[[chr]]$size
    z <- counts[[chr]]
    n <- matrix(z[,"n"],ncol=2)
    m <- matrix(z[,"m"],ncol=2)
    multiplicity <- z[,"rows"]
    state <- filter(qc,chrom==chr)
    stopifnot(all(m<=n),all(multiplicity<=z[,"n"]),sum(multiplicity)==state$retained_rows,
              max(n)<65536L,min(multiplicity)>=0L,max(multiplicity)<=if (pooled) 4L else 1L)
    if (pooled) stopifnot(max(multiplicity)>=1L)
    stats <- data.frame(state,dyads=sum(pmax(n[,1],n[,2])>0),paired=sum(pmin(n[,1],n[,2])>0),
              forward=sum(n[,1]>0),reverse=sum(n[,2]>0),modified=sum(m),depth=sum(n),max_depth=max(n))
    if (pooled) for (k in 1:4) stats[[paste0("multiplicity_",k)]] <- sum(multiplicity==k)
    summaries[[chr]] <- stats
    values[[chr]] <- array(c(m,n),c(size,2L,2L),dimnames=list(NULL,c("plus","minus"),c("m","n")))
  }
  output <- file.path(gabel_grids,paste0(gsm,".rds"))
  saveRDS(values,output)
  description <- data.frame(gsm,label,source=file$sha256,sha256=file_sha(output),bytes=file.size(output),
                             t(totals),row.names=NULL)
  checks <- data.frame(gsm,pooled,rate,lower=min(expected),upper=max(expected),retained=sum(qc$retained_rows),
                 excluded=sum(qc$autosomal_rows-qc$retained_rows),reversed=sum(qc$reversed))
  print(checks)
  list(file=description,checks=checks,regions=bind_rows(summaries),repeated=repeated)
}
parts <- parallel::mclapply(seq_along(gabel_ids),measure_sample,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(gabel_ids[bad[1]]," ",parts[[bad[1]]])
for (key in c("file","checks","regions","repeated")) {
  name <- switch(key,file="gabel_files",checks="placement_checks",regions="gabel_support",repeated="first_repeats")
  out <- bind_rows(lapply(parts,"[[",key))
  write_precise(out,file.path(gabel_tables,paste0(name,".tsv")))
}
cat(length(parts),"strand arrays saved in",gabel_grids,"\n")
