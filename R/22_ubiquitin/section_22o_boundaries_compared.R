# 22_ubiquitin/section_22o_boundaries_compared.R
# Does changing interval geometry alter individual shares or primarily
# cancel within the date-specific genotype comparison?
# Unit: one library and one matched date for each of four definitions.
# Inputs: 22n alternatives and the corresponding historical 22e shares.
# Outputs: tables/geometry/comparison_*.tsv and exact base-level contrasts.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22o_boundaries_compared.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- overlay_root
dir <- file.path(out,"geometry")
primary <- fread(file.path(out,"historical/library_shares.tsv"))[mark=="H2AK119ubLate"]
dates <- fread(file.path(out,"historical/date_effects.tsv"))[mark=="H2AK119ubLate"]
geometric <- fread(file.path(dir,"variant_library_shares.tsv"))
by_date <- fread(file.path(dir,"variant_date_effects.tsv"))
classes <- rev(class_names[1:7])
setnames(dates,c("ov_up","ov_down"),c("ub_up_any","ub_down_any"))
dates[,me3_only_minus_quiet:=me3_only-quiet]
dates[,me3_only_minus_active:=me3_only-active]

# 22o.1  An exact base-level definition and its reference contrasts ----
exact <- geometric[variant=="exact"]
exact_dates <- by_date[variant=="exact"][order(date)]
metrics <- rbindlist(lapply(c(classes,"ub_up","ub_down"),function(name) {
  z <- exact_dates[[name]]
  share <- exact[[paste0("share_",name)]]
  day <- setNames(as.list(z),paste0("date_",exact_dates$date))
  cbind(data.table(class=name),as.data.table(day),
        data.table(mean_over_dates=mean(z),sd_over_dates=sd(z),n_dates_positive=sum(z>0),
                   ctrl_mean_share=mean(share[exact$genotype=="ctrl"]),mut_mean_share=mean(share[exact$genotype=="mut"])))
}))
comparisons <- list(c("me3_only","quiet_genic"),c("me3_only","quiet_inter"),c("me3_only","active"),
                    c("bivalent","active"),c("ub_other","active"))
contrasts <- rbindlist(lapply(comparisons,function(pair) {
  difference <- exact_dates[[pair[1]]] - exact_dates[[pair[2]]]
  days <- setNames(as.list(difference),paste0("date_",exact_dates$date))
  cbind(data.table(contrast=paste(pair,collapse=" - ")),as.data.table(days),mean_over_dates=mean(difference))
}))
write_precise(metrics,file.path(dir,"date_effects.tsv"))
write_precise(contrasts,file.path(dir,"contrasts.tsv"))
print(contrasts)

# 22o.2  Vary one definition at a time ----
# Compare the same twelve preparations by accession. The historical
# overlay numerators here deliberately include inaccessible bases.
summaries <- displacements <- list()
for (v in unique(geometric$variant)) {
  x <- geometric[variant==v][match(primary$srr,srr)]
  y <- by_date[variant==v][match(dates$date,date)]
  stopifnot(identical(x$srr,primary$srr),all(y$date==dates$date))
  summary <- list(variant=v)
  residuals <- list()
  for (name in classes) {
    gap <- log2(x[[paste0("share_",name)]]/primary[[paste0("s_",name)]])
    summary[[paste0(name,"_mean_log2")]] <- mean(gap)
    summary[[paste0(name,"_maxabs_log2")]] <- max(abs(gap))
    residuals[[name]] <- x[[paste0("n_",name)]]-primary[[paste0("n_",name)]]
  }
  summary$ub_up_any_count_mean_log2 <- mean(log2(x$n_ub_up_any/primary$n_ov_up))
  summary$ub_down_any_count_mean_log2 <- mean(log2(x$n_ub_down_any/primary$n_ov_down))
  difference <- do.call(cbind,residuals)
  summary$libraries_with_identical_class_counts <- sum(rowSums(abs(difference))==0)
  summary$max_abs_count_diff_any_class <- max(abs(difference))
  summary$excluded_vs_unreadable_max_abs <- max(abs(x$n_excluded-primary$n_unreadable))
  summaries[[v]] <- as.data.table(summary)
  for (name in c(classes,"quiet","outside_peaks","ub_up_any","ub_down_any","me3_only_minus_quiet","me3_only_minus_active")) {
    shift <- y[[name]]-dates[[name]]
    displacements[[paste(v,name)]] <- data.table(variant=v,group=name,variant_mean_over_dates=mean(y[[name]]),
       original_mean_over_dates=mean(dates[[name]]),diff_mean=mean(shift),max_abs_diff_any_date=max(abs(shift)))
  }
}
comparison <- rbindlist(summaries)
deviations <- rbindlist(displacements)
print(comparison[,.(variant,libraries_with_identical_class_counts,max_abs_count_diff_any_class)])
print(deviations[group=="me3_only_minus_quiet"])
write_precise(comparison,file.path(dir,"comparison_library_shares.tsv"))
write_precise(deviations,file.path(dir,"comparison_date_effects.tsv"))
territory <- fread(file.path(out,"territory.tsv"))[,.(original_50bp=sum(bp)),by=cls]
territory[cls=="unreadable",cls:="excluded"]
joint <- merge(fread(file.path(dir,"variant_class_bp.tsv")),territory,by.x="class",by.y="cls")
write_precise(joint,file.path(dir,"comparison_class_bp.tsv"))
cat("Saved the exact and rounded comparisons in",dir,"\n")
