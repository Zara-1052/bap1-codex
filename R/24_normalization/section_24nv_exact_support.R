# 24_normalization/section_24nv_exact_support.R
# Do regional thresholds at exactly one half change the estimated scales?
# Unit is a 10 or 100 kb window. Count the 50 bp slots before division.
# Inputs are 24nc, 24nf–k and the 24nj fit memberships.
# Outputs are tables/exact/library_scales*, fitted decision changes,
# new genotype and class effects and direct comparisons to the old support.
# Working directory is research/R
# Rscript 24_normalization/section_24nv_exact_support.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/independent_scales.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"exact")
dir.create(out,showWarnings=FALSE)
panels <- readRDS(file.path(root,"peaks.rds"))
q <- c(.005,.01,.05)
tables <- list()
for (kind in c("adult","esc")) {
  grid <- readRDS(bin_file(root,kind))
  # 24nc reads the 1 kb fractions as exact multiples of 1/20. Resolve
  # the 10 kb decision using the original padding of the final window.
  kb <- grid$kb
  ten <- block_id(kb,10L)
  hundred <- block_id(kb,100L)
  slots <- round(kb$rf*20)
  readable10 <- as.numeric(rowsum(slots,ten,reorder=FALSE))
  eligible10 <- readable10>=100L
  stopifnot(identical(eligible10,grid$kb10$rf_direct>=.5))
  # M8 divided by the number of existing 1 kb portions. Do not add
  # extra 1 kb portions to the tail under this estimator.
  readable100 <- as.numeric(rowsum(slots,hundred,reorder=FALSE))
  grid$kb100[,exact:=readable100/(20*tabulate(hundred))]
  grid$kb100[,territory:=readable100/20]
  grid$kb10[,exact:=readable10/200]
  grid$kb10[,different:=(rf>=.5)!=eligible10]
  print(head(grid$kb10[different==TRUE],3L))
  write_precise(grid$kb10[different==TRUE],file.path(out,paste0(kind,"_changed_bins.tsv")))
  cat(kind,sum(grid$kb10$different),"10 kb support changes\n")
  grid$kb10[,rf:=exact]
  tables[[kind]] <- list(kb10=grid$kb10,kb100=grid$kb100)
}

# 24nv.1  Refit only the methods that use the revised regions ----
# The first release starts with the previously corrected plotted labels.
# Each changed normalization is recalculated from counts, including all
# selection splits and the threshold used to reject very sparse shapes.
diagnostic <- changes <- list()
for (release in names(suffixes)) {
  corrected <- if (release=="main") "_combined" else suffixes[[release]]
  original <- fread(file.path(root,paste0("library_scales",corrected,".tsv")),
                    colClasses=list(character="unit"),na.strings="NA")
  results <- list()
  groups <- unique(original[,.(system,mark)])
  for (i in seq_len(nrow(groups))) {
    kind <- groups$system[i]
    assay <- groups$mark[i]
    id <- paste(kind,assay,sep="_")
    tag <- paste0(id,suffixes[[release]])
    a <- original[system==kind & mark==assay]
    grid <- tables[[kind]]
    matrix <- readRDS(matrix_file(root,kind,assay,release))
    prior <- readRDS(file.path(root,"anchors",paste0(tag,".rds")))
    stopifnot(identical(a$name,prior$ids),identical(a$name,colnames(matrix$kb10)))
    keep <- grid$kb10$rf>=.5
    used <- keep & rowSums(matrix$kb10)>0
    peak_free <- used & grid$kb10$peakfree
    tmm <- function(included) {
      model <- edgeR::DGEList(counts=matrix$kb10[included,,drop=FALSE],lib.size=a$N)
      factors <- edgeR::calcNormFactors(model,method="TMM")$samples$norm.factors
      log2(a$N/(a$N*factors))
    }
    a[,M4a_tmm_bins10k:=tmm(used)]
    a[,M4b_tmm_bins10k_peakfree:=tmm(peak_free)]
    ratio <- ratio_scale(matrix$kb10[keep,,drop=FALSE])
    a[,M5_median_ratio_bins10k:=log2(N/ratio$factors)]
    stable <- list()
    for (rule in c("M9a","M9b")) {
      stable[[rule]] <- held_scales(matrix$kb10,grid$kb10,panels[[id]],a,rule)
      a[,(paste0(rule,"_invariant_heldout")):=stable[[rule]]$scale]
    }
    rf100 <- grid$kb100$exact
    definitions <- list()
    for (shape in names(prior$shapes)) {
      weights <- if (shape=="territory") grid$kb100$territory else prior$shapes[[shape]]$shape
      bounds <- background_bound(matrix$kb100,weights,rf100,q)
      definitions[[shape]] <- list(shape=weights,eligible=bounds$used,floor=bounds$floor,bound=bounds$value)
      for (j in seq_along(q)) {
        values <- -log2(bounds$value[j,])
        if (startsWith(shape,"input_")) {
          rows <- which(a$genotype==sub("^input_","",shape))
          set(a,i=rows,j=paste0("M8_bound_input_own_q",q[j]),value=values[rows])
        }
        a[,(paste0("M8_bound_",shape,"_q",q[j])):=values]
      }
      diagnostic[[paste(tag,shape)]] <- data.table(release=release,system=kind,mark=assay,shape=shape,
         threshold_changes=sum((prior$rf100>=.5)!=(rf100>=.5)),eligible_before=sum(prior$shapes[[shape]]$eligible),
         eligible_after=sum(bounds$used),membership_changes=sum(prior$shapes[[shape]]$eligible!=bounds$used))
    }
    saveRDS(list(used10=used,free10=peak_free,ratio_bins=which(keep)[ratio$used],
             splits=stable,rf100=rf100,shapes=definitions),file.path(out,paste0(tag,"_anchors.rds")))
    results[[id]] <- a
  }
  adjusted <- rbindlist(results)
  write_precise(adjusted,table_file(out,"library_scales",release))

  # 24nv.2  Preserve all unchanged terms from the depth calculation ----
  historical <- fread(table_file(root,"genotype_offsets_by_unit",release),colClasses=list(character="unit"))
  revised <- copy(historical)
  revised[,S:=vapply(seq_len(.N),function(i) {
    x <- adjusted[system==revised$system[i] & mark==revised$mark[i]]
    by_unit(x,x[[revised$method[i]]])[[revised$unit[i]]]
  },numeric(1L))]
  baseline <- if (release=="main")
       fread(file.path(root,"genotype_offsets_by_unit_combined.tsv"),colClasses=list(character="unit")) else historical
  ids <- c("system","mark","method","unit")
  stopifnot(all(vapply(ids,function(k)identical(historical[[k]],revised[[k]]) &&
                       identical(historical[[k]],baseline[[k]]),logical(1L))))
  changes[[release]] <- cbind(revised[,..ids],data.table(historical=historical$S,
       after_registration=baseline$S,exact=revised$S,eligibility_effect=revised$S-baseline$S,
       net_effect=revised$S-historical$S))
  summary <- revised[,.(mean=mean(S),std=sd(S),min=min(S),max=max(S),count=.N),by=.(system,mark,method)]
  share <- fread(table_file(root,"class_effects_by_unit",release),colClasses=list(character="unit"))
  share[revised,on=ids,S:=i.S]
  share[,effect:=share_effect+S]
  class_table <- dcast(share,system+mark+method~cls,value.var="effect",fun.aggregate=mean,fill=NA_real_)
  write_precise(revised,table_file(out,"genotype_offsets_by_unit",release))
  write_precise(summary,table_file(out,"genotype_offsets_summary",release))
  write_precise(share,table_file(out,"class_effects_by_unit",release))
  write_precise(class_table,table_file(out,"class_effects_summary",release))
}
shift <- rbindlist(changes,idcol="release")
print(shift[,.(n=.N,altered=sum(abs(eligibility_effect)>1e-12),largest=max(abs(eligibility_effect))),by=release])
write_precise(shift,file.path(out,"threshold_effects.tsv"))
write_precise(rbindlist(diagnostic),file.path(out,"background_changes.tsv"))
cat("Saved exact-slot normalization checks in",out,"\n")

