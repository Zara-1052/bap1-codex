# 65_gst_scale/section_65gs06_empirical_percentiles.R
# Which libraries could have been normalized together?
# Unit    One library's empirical 99th percentile within a specified set of bins.
# Inputs  65gs01 full heights and 65gs04 manual exclusions and library rosters.
# Outputs 65_gst_scale/tables/ percentile_groupings.tsv, p99_by_mask.tsv,
#         percentile_histograms/{chrom}.rds, percentile_membership.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs06_empirical_percentiles.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_scale/histograms.R")
lib <- gst_libraries()
membership <- read_scale("normalization_groups.tsv")
sets <- unique(membership$roster)
index <- lapply(sets,function(key) as.integer(strsplit(key,",",fixed=TRUE)[[1]]))
adults <- which(lib$stage=="adult")
folder <- file.path(scale_tables,"percentile_histograms")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
percentile <- .99
print(membership %>% distinct(grouping,group,n_set,roster))

# 1. A zero is included in a given library if another library in
# the same normalization set has a positive value. Construct the
# union independently for each input and output scale. A roster
# occurring under several rules has identical membership each time.
collect_chromosome <- function(chr) {
  mask <- read_scale(file.path("masks",paste0(chr,".rds")))
  stopifnot(identical(mask$manual,mask$independent))
  labels <- counts <- list()
  for (kind in c("norm","rnorm")) {
    grids <- lapply(lib$track,read_grid,chr=chr,kind=kind)
    codes <- lapply(grids,unpack_codes)
    positive <- lapply(seq_along(codes),function(i) {
      if(grids[[i]]$book[1]>0) rep(TRUE,length(codes[[i]])) else codes[[i]]>1L
    })
    for (k in seq_along(sets)) {
      ids <- index[[k]]
      any_signal <- Reduce("|",positive[ids])
      exclusion <- list(lab_rule=mask$manual)
      # Only the joint adult RPKM set tests the additional masks.
      # The first independent mask omitted X peaks. The later one
      # includes them. Also retain a strict half-open manual mask.
      if (kind=="norm" && identical(ids,adults)) {
        exclusion$minus_UP_windows <- mask$manual | (chr!="chrX" & mask$up)
        exclusion$minus_all_windows <- mask$manual | (chr!="chrX" & mask$all)
        exclusion$minus_UP_windows_withX <- mask$manual | mask$up
        exclusion$minus_all_windows_withX <- mask$manual | mask$all
        exclusion$half_open_manual <- mask$half_open
      }
      for (rule in names(exclusion)) {
        use <- any_signal & !exclusion[[rule]]
        id <- paste(kind,k,rule)
        labels[[id]] <- data.frame(chrom=chr,kind,roster=sets[k],variant=rule,nonzero=sum(any_signal),
             kept=sum(use),sha256=digest::digest(as.raw(use),algo="sha256",serialize=FALSE))
        for (i in ids) {
          h <- kept_heights(grids[[i]],codes[[i]],use)
          row <- paste(id,i)
          counts[[row]] <- data.frame(set=k,kind,variant=rule,library=i,h)
        }
      }
    }
    rm(grids,codes,positive)
    invisible(gc())
  }
  histogram <- data.table::rbindlist(counts)
  saveRDS(histogram,file.path(folder,paste0(chr,".rds")))
  cat(chr,nrow(histogram),"distinct heights across library sets\n")
  bind_rows(labels)
}
first <- collect_chromosome("chr1")
print(head(first[,1:6]))
other <- parallel::mclapply(chromosomes[-1],collect_chromosome,mc.cores=workers)
stopifnot(all(vapply(other,is.data.frame,TRUE)))
audit <- bind_rows(c(list(first),other))
write_precise(audit,file.path(scale_tables,"percentile_membership.tsv.gz"))

# 2. Pool empirical frequencies across chromosomes before finding
# each percentile. Taking a mean of chromosome percentiles would
# give every chromosome the same influence.
all_heights <- data.table::rbindlist(lapply(chromosomes,function(chr)
          readRDS(file.path(folder,paste0(chr,".rds")))))
observed <- all_heights[,.(kept_bins=sum(n),p99=height_quantile(value,n,percentile)),
                             by=c("set","kind","variant","library")]
observed <- as.data.frame(observed) %>% mutate(track=lib$track[library],roster=sets[set])
standard <- observed %>% filter(variant=="lab_rule") %>% dplyr::select(roster,track,kind,kept_bins,p99)
grid <- membership %>% left_join(standard,by=c("roster","track"),relationship="many-to-many") %>%
    dplyr::select(grouping,group,kind,track,n_set,kept_bins,p99)
stopifnot(nrow(grid)==2*nrow(membership),!anyNA(grid),!anyDuplicated(grid[c("grouping","group","track","kind")]))
print(subset(grid,grouping=="adult_all" & group=="adult" & kind=="rnorm"))
write_precise(grid,file.path(scale_tables,"percentile_groupings.tsv"))

# 3. Summarize the adult masks separately from the grouping test.
adult_key <- paste(adults,collapse=",")
sensitivity <- observed %>% filter(kind=="norm",roster==adult_key) %>%
    mutate(batch=lib$batch[library],genotype=lib$genotype[library]) %>%
    dplyr::select(variant,track,batch,genotype,kept_bins,p99)
print(sensitivity %>% distinct(variant,kept_bins))
write_precise(sensitivity,file.path(scale_tables,"p99_by_mask.tsv"))
cat("Saved p99 for every library, grouping and mask in",scale_tables,"\n")
