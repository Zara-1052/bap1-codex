# 24_normalization/section_24nq_background_windows.R
# Do windows that set the background bound lose signal in independent samples?
# Unit is a 100 kb window and a choice of two selection dates.
# Inputs are 24nc and 24nd adult H2AK119ub counts, 24nh IgG backgrounds,
# 24nj retained windows and GENCODE vM25 names and intervals.
# Outputs include m8_bound_windows*, m8_quantile_profile.tsv and the
# independent n4_bound_windows_selection.tsv and selected split IDs.
# Working directory is research/R
# Rscript 24_normalization/section_24nq_background_windows.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/independent_scales.R")
root <- peak_result_dir("24_normalization","tables")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
input <- file.path(repos,"mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
considered <- c(.001,.0025,.005,.0075,.01,.02,.05,.1)
primary <- readRDS(matrix_file(root,"adult","H2AK119ub","main"))
mask <- readRDS(bin_file(root,"adult"))
shape <- readRDS(file.path(root,"igg_regions.rds"))$kb100
mass <- readRDS(file.path(root,"anchors/adult_H2AK119ub.rds"))
independent <- file.path(root,"independent")
lib <- fread(file.path(independent,"all_counts.tsv"),colClasses=list(character="unit"))[
                          system=="adult" & mark=="H2AK119ub"]
days <- sort(unique(lib$unit),method="radix")
stopifnot(identical(lib$name,primary$libraries$name),length(days)==4L)

# 24nq.1  Mark chemosensory and secretory clusters without using signal ----
# The original overlap used the vendor Start and End fields directly.
# Match the historical coordinates here. Use one hit per 100 kb window.
pattern <- "^(Olfr|Vmn1r|Vmn2r|Mup[0-9]|Skint|Esp[0-9]|Scgb|Klk1b|Defb|Obp|Tas2r)"
genes <- read_gene_spans(input)
family <- genes[grepl(pattern,name)]
coordinates <- mask$kb100[,.(chrom,start,end=start+100000L)]
coordinates[,chemosensory:=overlaps_bed(coordinates,family)]

# 24nq.2  Select the lowest 1% in each library and inspect their effects ----
# Eligibility and the shape denominator differ slightly between the
# original and independent reviews. Keep both as well as an integer
# implementation of the half-readable criterion.
log_shares <- function(counts,use)
  log2(sweep(counts[use,,drop=FALSE],2L,colSums(counts),"/")+1e-12)
date_effects <- function(logs) {
  vapply(days,function(u) {
    present <- lib$unit==u
    rowMeans(logs[,present & lib$genotype=="mut",drop=FALSE])-
      rowMeans(logs[,present & lib$genotype=="ctrl",drop=FALSE])
  },numeric(nrow(logs)))
}
key <- block_id(mask$kb,100L)
slots <- as.numeric(rowsum(round(mask$kb$rf*20),key,reorder=FALSE))
for (rule in c("historical","exact")) {
  destination <- if (rule=="historical") root else file.path(root,"exact")
  dir.create(destination,showWarnings=FALSE)
  rf <- if (rule=="historical") mass$rf100 else slots/(20*tabulate(key))
  estimate <- background_bound(primary$kb100,shape$IgG1,rf,considered)
  included <- estimate$used
  threshold <- estimate$value[match(.01,considered),]
  calls <- sweep(estimate$ratio,2L,threshold,"<=")
  effects <- date_effects(log_shares(primary$kb100,included))
  windows <- coordinates[included,.(chrom,start,chemosensory)]
  windows[,n_libraries_setting:=rowSums(calls)]
  windows[,share_effect:=rowMeans(effects)]
  windows[,fraction:=rf[included]]
  labels <- c("all eligible windows","windows at or below the 0.01 quantile in >=1 library",
              "windows at or below the 0.01 quantile in >=6 libraries")
  table <- rbindlist(lapply(seq_along(labels),function(i) {
    threshold <- c(0,1,6)[i]
    x <- windows[n_libraries_setting>=threshold]
    data.table(group=labels[i],n=nrow(x),mean_rf=mean(x$fraction),
       frac_chemosensory=mean(x$chemosensory),mean_share_effect=mean(x$share_effect),
       median_share_effect=median(x$share_effect))
  }))
  print(table)
  write_precise(table,file.path(destination,"m8_bound_windows.tsv"))
  write_precise(windows[n_libraries_setting>0,.(chrom,start,n_libraries_setting,share_effect,
                  chemosensory)][order(-n_libraries_setting)],file.path(destination,"m8_bound_windows_list.tsv"))
  grid <- rbindlist(lapply(seq_along(considered),function(j) {
    d <- by_unit(lib,-log2(estimate$value[j,]))
    data.table(q=considered[j],S_mean=mean(d),S_min=min(d),S_max=max(d))
  }))
  write_precise(grid,file.path(destination,"m8_quantile_profile.tsv"))
  saveRDS(list(windows=windows,calls=calls,by_date=effects),file.path(destination,"m8_measurements.rds"))
}

# 24nq.3  Cross-fit selection against other dates ----
# The first diagnostic sees the same signal twice. Select windows using
# two dates and estimate their effect on the other two. Repeat with
# controls only to remove direct selection on the mutant measurement.
alternate <- recount_matrix(root,lib,"kb100")
stopifnot(all(alternate==primary$kb100))
rf <- mask$kb100$rf
shapes <- list(IgG1=shape$IgG1_area,territory=float32(rf*100000))
checks <- ids <- list()
for (kind in names(shapes)) {
  shape_values <- shapes[[kind]]
  valid <- rf>=.5
  support <- valid & shape_values>quantile(shape_values[valid],.05)
  y <- shape_values[support]
  if (kind=="territory") {
    np <- reticulate::import("numpy",convert=FALSE)
    v <- np$asarray(y,dtype="float32")
    expected <- array_from_file(np$divide(v,np$sum(v)))
  } else expected <- y/sum(y)
  ratio <- sweep(alternate[support,,drop=FALSE],2L,colSums(alternate),"/")/expected
  low <- sweep(ratio,2L,apply(ratio,2L,quantile,probs=.01,names=FALSE),"<=")
  observed <- date_effects(log_shares(alternate,support))
  chemo <- coordinates$chemosensory[support]

  compare_windows <- function(selected,evaluate) {
    difference <- rowMeans(observed[,evaluate,drop=FALSE])
    data.table(n_windows=sum(selected),mean_share_effect_selected=mean(difference[selected]),
               mean_share_effect_all=mean(difference),frac_chemo_selected=mean(chemo[selected]),
               frac_chemo_all=mean(chemo))
  }
  for (who in c("both genotypes","controls only")) {
    allowed <- if (who=="both genotypes") rep(TRUE,nrow(lib)) else lib$genotype=="ctrl"
    label <- if(who=="both genotypes") "in-sample, any of 12 libraries (unit)" else "in-sample, any control library only"
    shown <- rowSums(low[,allowed,drop=FALSE])>0
    checks[[paste(kind,who,"same")]] <- cbind(data.table(shape=kind,selection=label,eval_dates="all 4"),
                                            compare_windows(shown,days))
    split <- list()
    for (train in combn(days,2L,simplify=FALSE)) {
      evaluate <- setdiff(days,train)
      selected <- rowSums(low[,allowed & lib$unit %in% train,drop=FALSE])>0
      label <- paste(train,collapse=",")
      split[[label]] <- compare_windows(selected,evaluate)
      ids[[paste(kind,who,label)]] <- data.table(shape=kind,who=who,train=label,
                    evaluate=paste(evaluate,collapse=","),window=which(support)[selected]-1L)
    }
    results <- rbindlist(split)
    limits <- range(results$mean_share_effect_selected)
    checks[[paste(kind,who,"held")]] <- cbind(data.table(shape=kind,
          selection=paste0("held out: 2 selection dates, ",who),eval_dates="other 2 (mean of 6 splits)"),
          results[,lapply(.SD,mean)],data.table(split_range=sprintf("%.3f to %.3f",limits[1L],limits[2L])))
  }
}
table <- rbindlist(checks,fill=TRUE)
print(table)
write_precise(table,file.path(independent,"n4_bound_windows_selection.tsv"))
write_precise(rbindlist(ids),file.path(independent,"n4_split_windows.tsv.gz"))
cat("Saved fitted and held-out window diagnostics in",root,"\n")

