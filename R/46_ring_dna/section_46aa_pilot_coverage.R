# 46_ring_dna/section_46aa_pilot_coverage.R
# Does the shallow pilot support the difference seen by evoC on identical CpGs?
# Unit: summit region, measurement geometry and pair of pilot donors.
# Inputs: 46o groups, 03a peaks, 01b/c/e common sites, counts and pilot WGBS.
# Outputs: 46_ring_dna/tables/pilot_coverage.tsv.gz and pilot_bs.tsv
# Working directory: research/R
# Rscript 46_ring_dna/section_46aa_pilot_coverage.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/precision.R")
source("46_ring_dna/pool_effects.R")
tables <- "46_ring_dna/tables"
sites <- data.table::fread(file.path(tables,"group_summits.tsv.gz"),data.table=FALSE)
modes <- list(pooled=1:4,"0_2"=c(1,3),"0_3"=c(1,4),"1_2"=c(2,3),"1_3"=c(2,4))
groups <- c("both_active","both_other","ub_active","ub_other")
samples <- c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
read_peak <- function(panel) {
  z <- data.table::fread(file.path("03_regions/tables",paste0(panel,".tsv.gz")),data.table=FALSE)
  data.frame(panel,row=seq_len(nrow(z))-1L,z[c("chrom","start","end","center")])
}
ref <- bind_rows(lapply(c("ring","ub"),read_peak))
loci <- left_join(sites,ref,by=c("panel","row","center","chrom"),relationship="one-to-one")
loci$index <- seq_len(nrow(loci))-1L
stopifnot(!anyNA(loci$start))
print(count(loci,panel,group))

# 1. Apply the common fraction grid and positive adult denominators
# before consulting pilot coverage. The four male donors also contributed
# to adult evoC pools. This tests chemistry on partly shared tissue.
pilot_windows <- function(chr) {
  pilot <- readRDS(file.path("01_measurements/wgbs",paste0(chr,".rds")))
  grid <- read_sites(chr)
  calls <- read_counts("adult",chr)
  x <- loci[loci$chrom==chr, ]
  stopifnot(identical(dimnames(pilot$counts)[[2]],samples),all(pilot$pos==grid$pos))
  depth <- calls[,,"num_modC"]+calls[,,"num_C"]
  common <- grid$common & rowSums(depth<=0)==0
  bounds <- site_bounds(grid$pos[common],x$center-200L,x$center+201L)
  stopifnot(all(bounds$n==x$N_core))
  any_pilot <- common & rowSums(pilot$counts)>0
  w <- pilot$counts[any_pilot,, ]
  pos <- grid$pos[any_pilot]
  total <- 100*calls[any_pilot,,"num_modC"]/depth[any_pilot, ]
  change <- rowMeans(total[,5:8])-rowMeans(total[,1:4])
  np <- reticulate::import("numpy",convert=FALSE)
  records <- list()
  for (mode in names(modes)) {
    if (mode=="pooled") {
      ctrl <- w[,1, ]+w[,2, ]
      mut <- w[,3, ]+w[,4, ]
    } else {
      ctrl <- w[,modes[[mode]][1], ]
      mut <- w[,modes[[mode]][2], ]
    }
    n_ctrl <- rowSums(ctrl)
    n_mut <- rowSums(mut)
    observed <- n_ctrl>0 & n_mut>0
    values <- cbind(wt=100*ctrl[observed,"m"]/n_ctrl[observed],mut=100*mut[observed,"m"]/n_mut[observed],
       evoC=change[observed],wt_depth=n_ctrl[observed],mut_depth=n_mut[observed])
    prefix <- rbind(0,array_from_file(np$cumsum(np$array(values),axis=0L,dtype="float64")))
    colnames(prefix) <- colnames(values)
    windows <- list(core=around_center(x,200L),near=around_center(x,500L),body=x)
    for (region in names(windows)) {
      limits <- windows[[region]]
      b <- site_bounds(pos[observed],limits$start,limits$end)
      sum <- prefix[b$right+1L,,drop=FALSE]-prefix[b$left+1L,,drop=FALSE]
      average <- float32(sum/ifelse(b$n>0,b$n,NA_real_))
      records[[length(records)+1L]] <- data.frame(x[c("index","panel","chrom","row","group")],
        region,mode,n=b$n,average,pilot=float32(average[,"mut"]-average[,"wt"]))
    }
  }
  cat(chr,nrow(x),"summits,",length(pos),"eligible dyads with pilot counts\n")
  bind_rows(records)
}
source("shared/external_sites.R")
by_chr <- parallel::mclapply(autosomes,pilot_windows,mc.cores=workers)
bad <- which(!vapply(by_chr,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",by_chr[[bad[1]]])
summary <- bind_rows(by_chr)
write_precise(summary,file.path(tables,"pilot_coverage.tsv.gz"))

# 2. A covered summit receives one vote in the main analysis. Also
# retain site weighting. Leave contrasts missing when an arm is empty.
tests <- list(gap_gain=c(1,-1,0,0),gap_other=c(0,0,1,-1),additional=c(1,-1,-1,1))
estimates <- list()
for (x in split(summary,paste(summary$panel,summary$mode,summary$region))) {
  stopifnot(!anyDuplicated(x$index))
  header <- x[1,c("panel","region","mode")]
  signals <- rows <- list()
  for (group in groups) {
    selected <- x[x$group==group, ]
    observed <- selected[selected$n>0, ]
    row <- data.frame(header,group,loci=nrow(selected),used=nrow(observed),sites=sum(observed$n))
    if (nrow(observed)) {
      signals[[group]] <- omit_chromosome(observed$chrom,observed[c("pilot","evoC")])
      row$pilot_site <- weighted.mean(observed$pilot,observed$n)
      row$evoC_site <- weighted.mean(observed$evoC,observed$n)
    }
    rows[[group]] <- row
  }
  for (name in names(tests)) {
    coefs <- setNames(tests[[name]],groups)
    required <- groups[coefs!=0]
    if (!all(required %in% names(signals))) next
    signals[[name]] <- Reduce("+",lapply(required,function(g) coefs[g]*signals[[g]]))
    rows[[name]] <- data.frame(header,group=name)
  }
  for (name in names(signals)) {
    interval <- genomic_interval(signals[[name]])
    for (j in 1:2) {
      field <- interval$measure[j]
      rows[[name]][[field]] <- interval$value[j]
      rows[[name]][[paste0(field,"_lower")]] <- interval$lo[j]
      rows[[name]][[paste0(field,"_upper")]] <- interval$hi[j]
    }
  }
  estimates[[length(estimates)+1L]] <- bind_rows(rows)
}
results <- bind_rows(estimates)
print(filter(results,panel=="ub",mode=="pooled",region=="core") %>%
        select(group,loci,used,sites,pilot,pilot_lower,pilot_upper,evoC))
write_precise(results,file.path(tables,"pilot_bs.tsv"))
cat("All pilot estimates and supporting dyads saved in",tables,"\n")
