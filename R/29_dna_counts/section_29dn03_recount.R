# 29_dna_counts/section_29dn03_recount.R
# How do reads, dyads and unresolved modification types contribute to regional signal?
# Unit    one fixed region, one DNA pool, one depth policy and one measurement
# Inputs  29dn01–02 membership and 01b-c old rates and integer measurements
# Outputs seven regional tables, independent site and interval checks and a worked CpG example
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn03_recount.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
source("29_dna_counts/dyad_measurements.R")
source("29_dna_counts/within_window.R")
samples <- fread(file.path(out,"pools.tsv"))
windows <- fread(file.path(out,"windows.tsv.gz"))
coverage <- fread(file.path(out,"coverage.tsv"))
files <- fread("01_measurements/tables/count_sources.tsv")
tabix <- Sys.getenv("TABIX","/data2/codex/work/environments/mariner_env/bin/tabix")
dest <- file.path(out,"regional")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
keys <- c("landmark","chrom","center","start","end","region","side")
ids <- samples$sample_id

# 29dn03.1  Trace one pool and region to the integer counts ----
# Both modified and unmodified calls enter the usable read count.
# A modified but unresolved call enters the numerator of full
# modification, and is absent from both typed numerators.
example <- windows[1L]
one <- readRDS(file.path(out,"membership",paste0(example$chrom,".rds")))
region <- match(example$index,one$windows)
where <- one$site[one$region==region]
pool <- samples[stage=="adult",sample_id][1L]
x <- read_counts("adult",example$chrom)[one$dyads$grid_row[where],pool,]
example_dyads <- cbind(one$dyads[where,.(pos,observed,depth_min,depth_max)],as.data.table(x))
example_dyads[,depth:=num_modC+num_C]
example_dyads[,unknown:=num_modC-num_mC-num_hmC]
print(head(example_dyads))
print(example_dyads[observed==TRUE,.(dyads=.N,equal=mean(num_hmC/depth),pooled=sum(num_hmC)/sum(depth))])
write_precise(example_dyads,file.path(out,"example_dyads.tsv"))

# 29dn03.2  Verify two unfiltered intervals directly in each adult export ----
# The stored coordinate is zero-based. Tabix uses a one-based region.
# Query two extra bases at either end and match the exact grid positions.
tabix_region <- function(region,sample,positions,expected) {
  path <- files$path[match(sample,files$sample_id)]
  contig <- sub("^chr","",region$chrom)
  range <- sprintf("%s:%d-%d",contig,max(1L,region$start-1L),region$end+2L)
  rows <- fread(cmd=paste(shQuote(tabix),shQuote(path),shQuote(range)),
      header=FALSE,sep="\t",col.names=c("chrom","start","num_modC","num_mC","num_hmC","num_C","num_total","strand"))
  stopifnot(all(as.character(rows$chrom)==contig),all(rows$strand=="."),!anyDuplicated(rows$start))
  index <- match(positions,rows$start-1L)
  actual <- as.matrix(rows[index,..fields])
  actual[is.na(index),] <- 0L
  if (!all(actual==expected)) {
    issue <- which(actual!=expected,arr.ind=TRUE)[1L,]
    stop(sample," ",region$chrom," ",positions[issue[1L]]," ",fields[issue[2L]])
  }
  data.table(chrom=region$chrom,window=region$index,sample=sample,query=range,
             positions=length(index),absent=sum(is.na(index)))
}

# 29dn03.3  Apply seven policies to the same assignment matrix ----
# Equal-dyad means divide by usable count at each site first.
# Pooled estimates add all numerators and depths before division.
# Depth and excluded reads are always means per retained CpG.
recount <- function(chr) {
  selected <- readRDS(file.path(out,"membership",paste0(chr,".rds")))
  dyads <- selected$dyads
  d <- windows[selected$windows]
  index <- dyads$grid_row
  raw <- window_counts(chr,index,samples)
  old <- read_sites(chr)$milli[index,,,drop=FALSE]/1000
  y <- list(old_m=old[,,"mc"],old_h=old[,,"hmc"],m=raw[,,"num_mC"],h=raw[,,"num_hmC"],
           mod=raw[,,"num_modC"],total=raw[,,"num_total"])
  y$depth <- y$mod+raw[,,"num_C"]
  y$untyped <- y$mod-y$m-y$h
  stopifnot(min(y$untyped)>=0L,all(y$depth<=y$total),min(y$depth[,1:8])>0L,
    all((rowSums(y$depth>0L)==nrow(samples))==dyads$observed),
    identical(colnames(y$m),ids),identical(colnames(y$old_m),ids))
  intervals <- list()
  for (row in which(d$tabix)) {
    member <- which(dyads$pos>=d$start[row] & dyads$pos<d$end[row])
    stopifnot(length(member)>0L)
    for (pool in samples[stage=="adult",sample_id]) {
      intervals[[paste(row,pool)]] <- tabix_region(d[row],pool,dyads$pos[member],raw[member,pool,])
    }
  }
  links <- window_incidence(selected,nrow(d))
  groups <- probes <- list()
  for (mode in policies) {
    result <- window_values(mode,y,links,dyads)
    table <- cbind(d[,c("index",keys),with=FALSE],ncg=result$ncg,mismatch=result$mismatch)
    for (name in names(result$values)) {
      matrix <- result$values[[name]]
      stopifnot(identical(colnames(matrix),ids))
      table[,(paste0(name,"_",ids)):=as.data.table(matrix)]
    }
    groups[[mode]] <- table

    # 29dn03.4  Test selected windows without the sparse representation ----
    for (row in which(d$direct)) {
      use <- dyads$pos>=d$start[row] & dyads$pos<d$end[row] & dyads[[mode]]
      stopifnot(sum(use)==result$ncg[row])
      if (!any(use)) next
      direct <- direct_window(mode,y,use)
      error <- vapply(names(direct),function(name) max(abs(direct[[name]]-result$values[[name]][row,])),0)
      if (max(error)>1e-12) stop(chr," window ",d$index[row]," ",mode," error ",max(error))
      probes[[paste(mode,row)]] <- data.table(chrom=chr,index=d$index[row],mode=mode,
                                   local_zero_based=row-1L,ncg=sum(use),largest=max(error))
    }
  }
  cat(format(Sys.time()),chr,nrow(d),"intervals measured and",length(probes),"direct checks\n")
  list(values=groups,direct=rbindlist(probes),tabix=rbindlist(intervals))
}
results <- parallel::mclapply(coverage$chrom,recount,mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(coverage$chrom[bad[1L]]," ",results[[bad[1L]]])
direct <- rbindlist(lapply(results,"[[","direct"))
export <- rbindlist(lapply(results,"[[","tabix"))
write_precise(direct,file.path(out,"direct_checks.tsv"))
write_precise(export,file.path(out,"export_checks.tsv"))
coverage[direct[,.N,by=chrom],on="chrom",direct_checks:=i.N]
coverage[export[,.(total=sum(positions)),by=chrom],on="chrom",tabix_positions:=i.total]
write_precise(coverage,file.path(out,"quant_regions_check.tsv"))
print(coverage[,lapply(.SD,sum),.SDcols=names(coverage)[-1]])

# 29dn03.5  Restore the original row order, keeping every empty region ----
support <- list()
for (name in policies) {
  table <- rbindlist(lapply(results,function(x) x$values[[name]]))
  setorder(table,index)
  stopifnot(identical(table$index,windows$index),all(table$landmark==windows$landmark))
  support[[name]] <- table[,.(index,ncg,mismatch)]
  table[,index:=NULL]
  saveRDS(table,file.path(dest,paste0(name,".rds")))
}
support <- rbindlist(support,idcol="mode")
print(support[,.(windows=.N,empty=sum(ncg==0L),minimum=min(ncg),median=median(as.double(ncg))),by=mode])
write_precise(support,file.path(out,"regional_support.tsv.gz"))
cat("Saved all seven regional count summaries in",dest,"\n")
