# 63_chromatin_identity/section_63s_initial_coverage.R
# Historical study. How much core DNA remains if a laboratory fragment is counted only when read one starts on the left?
# Unit    One fragment midpoint per library in the core, both flanks and the Cre marker windows.
# Inputs  20a and 22 library keys, 20b full pairs, public adult fragments and 63m3 readable lengths.
# Outputs 63_chromatin_identity/initial/ counts for historical, all and collapsed templates.
# From research/R in mariner_env with BAP1_PAIR_DIR from 20b run   Rscript 63_chromatin_identity/section_63s_initial_coverage.R

source("shared/formats.R")
source("shared/precision.R")
source("63_chromatin_identity/locus_windows.R")
out <- "63_chromatin_identity/initial"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR")
public <- read.delim("20_fragments/tables/public_metadata.tsv")
key <- read.delim("22_ubiquitin/tables/library_key.tsv")
widths <- read.delim("63_chromatin_identity/tables/masked_widths.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)

# 1. The archived analysis used filenames, including original run
# accessions, as keys. Public dates came only from those accessions.
branches <- c(public_adult_and_p12="fragments",lab_bam_p12_ring1b="opus/fragments_halfpair_superseded",
              adult_me3="opus/fragments_me3_adult")
inventory <- do.call(rbind,lapply(names(branches),function(branch) {
  paths <- Sys.glob(file.path(work,"retained",branches[[branch]],"*.parquet"))
  data.frame(source=branch,file=sub("[.]parquet$","",basename(paths)),path=paths)
}))
idx <- match(inventory$file,public$run_accession)
inventory$library <- ifelse(is.na(idx),inventory$file,public$public_name[idx])
inventory$date <- public$collection_date[idx]
inventory$sex <- public$sex[idx]
inventory <- inventory[order(inventory$library,method="radix"),]
lab <- inventory$source=="lab_bam_p12_ring1b"
lab_key <- subset(key,input=="lab_bam")
sample <- lab_key$library[match(inventory$file[lab],lab_key$name)]
stopifnot(!anyNA(sample),!anyDuplicated(inventory$library),!anyDuplicated(lab_key$name))
inventory$pair_name <- NA_character_
inventory$pair_name[lab] <- paste0(sample,".parquet")
if (!nzchar(pair_dir) || !all(file.exists(file.path(pair_dir,inventory$pair_name[lab]))))
  stop("Provide the directory of 20b paired tables in BAP1_PAIR_DIR, including ",sample[1])
print(table(inventory$source))
write_precise(inventory,file.path(out,"fragment_inputs.tsv"))

# 2. The original fragments directory was replaced. The superseded
# copy retains the files that used the positive-TLEN rule.
# Compare their fragment coordinates, multiplicities and quality on all
# three chromosomes directly with the corresponding subset of 20b.
read_chromosome <- function(path,number,lab=FALSE) {
  pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
  fields <- c("ch","left","span",if (lab) c("q1","tlen_pos") else "mapq")
  table <- pq$read_table(path,columns=as.list(fields),use_threads=FALSE,
                         filters=list(reticulate::tuple("ch","=",as.integer(number))))
  rows <- reticulate::py_to_r(table$to_pandas(use_threads=FALSE))
  stopifnot(all(rows$ch==number))
  if (lab) {
    names(rows)[names(rows)=="q1"] <- "mapq"
    rows <- rows[rows$span>0L & rows$span<65535L,]
  }
  rows
}
template_keys <- function(d) {
  order <- order(d$left,d$span,d$mapq,method="radix")
  cbind(as.integer(d$left[order]),as.integer(d$span[order]),as.integer(d$mapq[order]))
}

# 3. Require read-one MAPQ 30 in the laboratory tables and the stored
# pair quality in public data. Restore the missing orientation first,
# then collapse identical endpoints after the quality filter.
coverage <- function(row) {
  versions <- c("historical","all","collapsed")
  counts <- matrix(0,nrow=length(versions),ncol=nrow(locus_windows),dimnames=list(versions,NULL))
  chr14 <- numeric(length(versions))
  diagnostics <- bins <- list()
  for (chrom in unique(locus_windows$chrom)) {
    number <- as.integer(sub("chr","",chrom))
    supplied <- read_chromosome(row$path,number)
    if (is.na(row$pair_name)) {
      x <- supplied
      legacy <- rep(TRUE,nrow(x))
    } else {
      x <- read_chromosome(file.path(pair_dir,row$pair_name),number,TRUE)
      legacy <- x$tlen_pos==1L
      left <- template_keys(x[legacy,])
      old <- template_keys(supplied)
      if (!identical(left,old)) stop(row$library," historical coordinate disagreement ",chrom)
      current <- file.path(work,"retained/opus/fragments",basename(row$path))
      current_keys <- template_keys(read_chromosome(current,number))
      if (!identical(current_keys,template_keys(x))) stop(row$library," full coordinate disagreement ",chrom)
      diagnostics[[chrom]] <- data.frame(library=row$library,chrom=chrom,observed=nrow(x),
                                          positive_tlen=sum(legacy),archived=nrow(old),current=nrow(current_keys))
    }
    keep <- x$mapq>=30L
    midpoint <- x$left+x$span%/%2L
    # Use a double key to avoid integer overflow for nested coordinates.
    stopifnot(all(x$span>0L & x$span<65536L))
    position <- as.double(x$left)*65536+x$span
    masks <- list(historical=keep & legacy,all=keep,
                  collapsed=keep & !duplicated(replace(position,!keep,NA_real_)))
    for (i in seq_along(masks)) {
      mid <- midpoint[masks[[i]]]
      for (j in which(locus_windows$chrom==chrom)) {
        counts[i,j] <- sum(mid>=locus_windows$start[j] & mid<locus_windows$end[j])
      }
      if (chrom=="chr14") {
        chr14[i] <- length(mid)
        if (startsWith(row$library,"H2AK119ubLate")) {
          local <- mid[mid>=31236000L & mid<31276000L]
          bins[[versions[i]]] <- data.frame(library=row$library,version=versions[i],
            start=seq(31236000L,31275500L,500L),n=tabulate((local-31236000L)%/%500L+1L,nbins=80L))
        }
      }
    }
  }
  result <- data.frame(row[c("source","file","library","date","sex")][rep(1,3),],version=versions,
    core=counts[,1],flank=rowSums(counts[,2:4]),chr14_total=chr14,
    atoh1_in=counts[,5],atoh1_bg=rowSums(counts[,6:7]),
    insertion_in=counts[,8],insertion_bg=rowSums(counts[,9:10]),row.names=NULL)
  cat(row$library,"core",result$core,"flank",result$flank,"\n")
  list(summary=result,bins=do.call(rbind,bins),diagnostic=do.call(rbind,diagnostics))
}

# 4. Density normalizes for non-N length. An intact allele need not
# give one, because enrichment can differ between core and flank.
records <- parallel::mclapply(seq_len(nrow(inventory)),function(i) coverage(inventory[i,]),
                              mc.cores=workers)
bad <- which(!vapply(records,is.list,TRUE))
if (length(bad)) stop(inventory$library[bad[1]]," ",records[[bad[1]]])
combine <- function(field) do.call(rbind,lapply(records,"[[",field))
d <- combine("summary")
d$genotype <- ifelse(grepl("mut",tolower(d$library)),"mut",
                     ifelse(grepl("ctrl",tolower(d$library)),"ctrl","?"))
d$readable_core_bp <- widths$readable[widths$region=="core"]
d$readable_flank_bp <- sum(widths$readable[widths$region!="core"])
d$core_per_flank_density <- (d$core/d$readable_core_bp)/(d$flank/d$readable_flank_bp)
d$atoh1_density_ratio <- ifelse(d$atoh1_bg>0,(d$atoh1_in/10000)/(d$atoh1_bg/2e6),NA_real_)
d$insertion_density_ratio <- ifelse(d$insertion_bg>0,(d$insertion_in/175000)/(d$insertion_bg/4e6),NA_real_)
write_precise(d,file.path(out,"fragment_coverage.tsv"))
write_precise(combine("bins"),file.path(out,"ub_scan.tsv"))
write_precise(combine("diagnostic"),file.path(out,"positive_tlen.tsv"))
original <- subset(d,version=="historical")
original$mark <- sub("(Early|Late)?(Ctrl|Mut|ctrl|mut).*$","",original$library)
groups <- aggregate(core_per_flank_density~mark+genotype,original,
                    function(x) c(n=length(x),median=median(x),min=min(x),max=max(x)))
summary <- data.frame(groups[c("mark","genotype")],groups$core_per_flank_density)
print(summary)
write_precise(summary,file.path(out,"historical_densities.tsv"))
cat(nrow(inventory),"library comparisons saved to",out,"\n")
