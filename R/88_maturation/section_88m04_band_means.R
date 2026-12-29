# 88_maturation/section_88m04_band_means.R
# Which bands retain measurements when every reference must observe the same sites?
# Unit: one window and coverage rule, with three equal-site percentages per sample.
# Inputs: 88m01 window keys and 88m02–03 laboratory and reference cytosines.
# Outputs: tables/{cg,cac}.rds, covered_cg.tsv and covered_cac.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m04_band_means.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/maturation_sites.R")
panel <- load_mature("panel")
cg <- readRDS(file.path(mature_sites,"cg_classes.rds"))
lab_cac <- readRDS(file.path(mature_sites,"cac_lab.rds"))
step <- 2^28
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Compare one, seven and all twelve mature classes. The CG
# reference threshold is applied at *each* Laas age. Two stricter
# analyses require separate measurements in both Granule halves.
rules <- data.frame(classes=c(1L,1L,7L,12L,7L,7L,7L),depth=c(5,5,5,5,1,10,5),
                    split=c(FALSE,TRUE,FALSE,FALSE,FALSE,FALSE,TRUE))
rules$tag <- with(rules,paste0("c",classes,"_depth",depth,ifelse(split,"_halves","")))
cac <- vapply(mature_cells,function(label) {
  x <- readRDS(file.path(mature_sites,paste0("cac_",label,".rds")))
  at_sites(x[,1],x[,2])
},numeric(nrow(lab_cac)))
print(rules)

# 2. Laboratory-only support keeps the maximum number of windows.
# For comparison with an external cell set, require shared values
# first and then give every cytosine a single vote within its band.
by_chromosome <- function(i) {
  chr <- mature_chrom[i]
  regions <- panel[panel$chrom==chr,]
  source <- readRDS(file.path(mature_sites,paste0("cg_",chr,".rds")))
  index <- findInterval(source$atlas_index,cg$index)
  stopifnot(all(index>=1L),all(cg$index[index]==source$atlas_index))
  class <- cg$percent[index,,drop=FALSE]
  profiles <- list(lab=window_profiles(source$pos,source$lab,regions,source$valid,"lab"))
  covered <- list()
  for (j in seq_len(nrow(rules))) {
    rule <- rules[j,]
    classes <- mature_cells[seq_len(rule$classes)]
    if (rule$split) classes <- c(classes,"g0","g1")
    values <- cbind(source$lab,source$laas,class[,classes,drop=FALSE])
    use <- complete.cases(values) & rowSums(source$depth<rule$depth)==0
    stopifnot(all(source$valid[use]))
    profiles[[rule$tag]] <- window_profiles(source$pos,values,regions,use,rule$tag)
    covered[[j]] <- data.frame(chrom=chr,coverage=rule$tag,dyads=nrow(values),
                                 qualifying=sum(use),lab_supported=sum(source$valid))
  }

  # 3. For CAC the laboratory comparison has two aggregate tracks
  # and no replicate-level estimates. Preserve each context separately.
  rows <- which(lab_cac$key>=i*step & lab_cac$key<(i+1)*step)
  pos <- lab_cac$key[rows]-i*step
  measured <- as.matrix(lab_cac[rows,c("ctrl","mut")])
  noncg <- totals <- list()
  for (k in c(0L,1L,7L,12L)) {
    tag <- if (k==0L) "lab" else paste0("c",k)
    data <- cbind(measured,cac[rows,seq_len(k),drop=FALSE])
    ok <- complete.cases(data)
    noncg[[tag]] <- window_profiles(pos,data,regions,ok,tag)
    totals[[tag]] <- data.frame(chrom=chr,coverage=tag,possible=length(pos),available=sum(ok))
  }
  cat(chr,nrow(regions),"windows,",sum(ok),"CACs shared with all 12 classes\n")
  list(cg=bind_rows(profiles),cac=bind_rows(noncg),covered_cg=bind_rows(covered),covered_cac=bind_rows(totals))
}
results <- parallel::mclapply(seq_along(mature_chrom),by_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(mature_chrom[bad[1]]," ",results[[bad[1]]])

# 4. A coverage rule can leave one band empty even if the other
# two contain many sites. Keep the empty profiles for support audits.
for (code in c("cg","cac")) {
  data <- bind_rows(lapply(results,"[[",code))
  stopifnot(!anyDuplicated(data[c("row","coverage")]))
  print(data %>% group_by(coverage) %>%
           summarize(core=sum(core_n>0),all_three=sum(core_n>0 & mid_n>0 & outer_n>0)))
  saveRDS(data,file.path(mature_tables,paste0(code,".rds")))
  label <- paste0("covered_",code)
  write_precise(bind_rows(lapply(results,"[[",label)),file.path(mature_tables,paste0(label,".tsv")))
}
cat("Saved both context profiles in",mature_tables,"\n")
