# Rscript verification/chromatin/check_22ab.R from research/R
# The archived arrays use exact integer bin labels and float32 readability.
# Every value and segment boundary must agree. Expression tolerances cover
# printing the source normalized counts and averaging 7 libraries.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
labels <- file.path(work,"retained/opus/ub_composition")
segments <- file.path(work,"retained/opus/me3_matching_segments")
out <- "22_ubiquitin/tables"
ref <- "../investigations/ub_composition"
registered <- file.path(ref,"sensitivity/results")
region <- readRDS(file.path(out,"segments.rds"))
archived <- read_parquet(file.path(segments,"segments.parquet"))
stopifnot(setequal(names(region),names(archived)), nrow(region)==nrow(archived))
fields <- rbindlist(lapply(names(region),function(k) {
  wrong <- which(region[[k]] != archived[[k]] | xor(is.na(region[[k]]),is.na(archived[[k]])))
  if (length(wrong)) {
    print(region[wrong[1]])
    print(archived[wrong[1],])
    stop("Segment discrepancy in ", k)
  }
  data.table(field=k,n=nrow(region),different=length(wrong))
}))
cat(nrow(region),"segments, all fields exact\n")
fwrite(fields,"verification/chromatin/22a_segments.tsv",sep="\t")
rm(region,archived)
gc()

# Independently compare the lab and full reference masks, shorter and
# longer flanks, the exact replicate build and each sensitivity annotation.
compare_array <- function(value,previous,chr,variable) {
  stopifnot(length(value) == length(previous))
  different <- which(value != previous | xor(is.na(value),is.na(previous)))
  if (length(different)) {
    j <- different[1L]
    stop(variable," differs at ",chr,":", (j-1)*50, " ", value[j], " vs ",previous[j])
  }
  data.table(chrom=chr,field=variable,n=length(value),different=length(different))
}
records <- list()
for (chr in mouse_autosomes) {
  current <- readRDS(file.path(out,"labels",paste0(chr,".rds")))
  extra <- readRDS(file.path(out,"labels",paste0(chr,"_extra.rds")))
  variants <- list(primary=c("lab","ovl","rf"),flank5000_rebuild=c("lab","ovl","rf"),
                   flank2000=c("lab2k","ovl","rf"),flank20000=c("lab20k","ovl","rf"),
                   fullmm10_flank5000=c("full","ovl","full_rf"),extra=c("dac","tierN","tierT"))
  for (source in names(variants)) {
    file <- if (source == "primary") "labels_50bp.npz" else paste0("labels_50bp_",source,".npz")
    keys <- paste0(if (source=="extra") variants$extra else c("lab","ovl","rf"),"_",chr)
    original <- read_npz(file.path(labels,file),keys)
    for (i in seq_along(keys)) {
      field <- variants[[source]][i]
      x <- if (source=="extra") extra[[field]] else current[[field]]
      key <- paste(chr,source,field,sep="_")
      records[[key]] <- compare_array(x,original[[keys[i]]],chr,paste(source,field,sep="_"))
    }
  }
  old_ids <- read_npz(file.path(segments,"binseg.npz"),chr)[[chr]]
  records[[paste(chr,"seg")]] <- compare_array(current$segment,old_ids,chr,"segment")
  cat(chr,length(old_ids),"bins exact\n")
}
fwrite(rbindlist(records),"verification/chromatin/22a_bins.tsv",sep="\t")
tab <- fread(file.path(ref,"results/crosstab_territory_bins.tsv"))
setnames(tab,1L,"cls")
compare_tables("22a_territory",file.path(out,"crosstab_territory_bins.tsv"),tab,"cls")
compare_tables("22b_expression",file.path(out,"gene_expression_tiers.tsv"),
               file.path(registered,"gene_expression_tiers.tsv"),c("chrom","start","end","name"),
               c("ctrl_norm","ctrl_tpm"),atol=1e-9,rtol=2e-12)

# Replay the 20,000 seeded draws from the independent label verification.
# Directly compare each bin to all unmerged intervals on its chromosome.
genes <- fread(file.path(out,"gene_expression_tiers.tsv"))
ac <- read_bed("/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed")
thresholds <- c(500,1000,2000,5000,10000,20000,50000,100000,200000,500000)
sizes <- vapply(mouse_autosomes,function(chr)length(readRDS(file.path(out,"labels",paste0(chr,".rds")))$lab),integer(1))
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(20261219L)
chromosome <- reticulate::py_to_r(rng$choice(19L,size=20000L,p=unname(sizes/sum(sizes))))
selected <- rbindlist(lapply(seq_along(mouse_autosomes),function(i) {
  chr <- mouse_autosomes[i]
  count <- sum(chromosome == i-1L)
  bins <- as.integer(reticulate::py_to_r(rng$integers(0L,as.integer(sizes[i]),size=as.integer(count))))
  target <- readRDS(file.path(out,"labels",paste0(chr,"_extra.rds")))
  g <- genes[chrom==chr]
  peak <- ac[chrom==chr]
  checks <- t(vapply(bins,function(b) {
    start <- b*50L
    end <- start + 50L
    midpoint <- start + 25L
    any_peak <- any(peak$start < end & peak$end > start)
    dmin <- min(pmax(midpoint - peak$end,peak$start - midpoint,0))
    within <- g$start < end & g$end > start
    c(any_ovl=any_peak,dmin=dmin,dac_chk=if (any_peak) 0 else 1+sum(thresholds<dmin),
      tierN_chk=max(c(0,g$tierN[within])),tierT_chk=max(c(0,g$tierT[within])))
  },numeric(5)))
  result <- cbind(data.table(chrom=chr,bin=bins,start=bins*50L,end=bins*50L+50L,dac_arr=target$dac[bins+1L],
                             tierN_arr=target$tierN[bins+1L],tierT_arr=target$tierT[bins+1L]),as.data.table(checks))
  result[, any_ovl := as.logical(any_ovl)]
  result
}))
selected[,id:=.I-1L]
compare_tables("22b_seeded_checks",selected,file.path(registered,"verify_arrays_sample.tsv.gz"),"id")
fwrite(selected,"verification/chromatin/22b_direct_checks.tsv.gz",sep="\t")
