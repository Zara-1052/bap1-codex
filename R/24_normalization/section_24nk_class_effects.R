# 24_normalization/section_24nk_class_effects.R
# Which chromatin classes change sign as the assumed scale changes?
# Unit is a mark, collection date or ESC pair, class and normalization.
# Inputs are 24nc midpoint counts and the fitted scales from 24nj.
# Outputs are tables/genotype_offsets* and class_effects*, including
# explicit levels for the historical and corrected assignments.
# Working directory is research/R
# Rscript 24_normalization/section_24nk_class_effects.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
root <- peak_result_dir("24_normalization","tables")
versions <- c(suffixes,rounding="_rounding",registered="_registered",combined="_combined")
classes <- c("me3_only","bivalent","active","ub_other","flank","quiet_inter","quiet_genic",
             "quiet","ov_up","ov_down","ov_invariant","hox","far100")
unit_difference <- function(x,units,genotypes) {
  d <- data.table(unit=units,genotype=genotypes,value=x)
  d <- d[!is.na(value),.(level=mean(value)),by=.(unit,genotype)]
  paired <- dcast(d,unit~genotype,value.var="level")
  paired[!is.na(ctrl) & !is.na(mut),.(unit,S=mut-ctrl)]
}

# 24nk.1  The active-site example ----
# A change in log share is an observed contrast. Every candidate scale
# adds the same within-date offset to each class for a single mark.
first <- fread(table_file(root,"library_counts","main"))[system=="adult" & mark=="H2AK119ub"]
depth <- unit_difference(log2(first$n_active/first$N),first$unit,first$genotype)
print(depth)

# 24nk.2  Compute all per-unit changes and retain the unscaled term ----
for (mode in names(versions)) {
  release <- if (mode %in% names(suffixes)) mode else "main"
  lib <- fread(table_file(root,"library_counts",release),colClasses=list(character="unit"))
  suffix <- unname(versions[mode])
  scales <- fread(file.path(root,paste0("library_scales",suffix,".tsv")),
                  colClasses=list(character="unit"),na.strings="NA")
  keys <- unique(scales[,.(system,mark)])
  methods <- grep("^M",names(scales),value=TRUE)
  changes <- offsets <- list()
  for (i in seq_len(nrow(keys))) {
    tissue <- keys$system[i]
    assay <- keys$mark[i]
    a <- scales[system==tissue & mark==assay]
    d <- lib[match(a$name,name)]
    stopifnot(identical(d$name,a$name),all(d$N==a$N),identical(d$unit,a$unit))
    d[,n_quiet:=n_quiet_inter+n_quiet_genic]
    list_classes <- if (tissue=="adult") classes else classes[!startsWith(classes,"ov_")]
    base <- rbindlist(lapply(list_classes,function(k) {
      raw <- d[[paste0("n_",k)]]/d$N
      estimates <- unit_difference(log2(raw),d$unit,d$genotype)
      estimates[,.(cls=k,unit,share_effect=S)]
    }))
    total <- unique(base[,.(unit)])[,.(cls="readable_total",unit,share_effect=0)]
    base <- rbind(base,total)
    for (method in methods) {
      y <- a[[method]]
      if (all(is.na(y))) next
      tag <- paste(tissue,assay,method)
      estimated <- unit_difference(y,a$unit,a$genotype)
      offsets[[tag]] <- estimated[,.(system=tissue,mark=assay,method=method,unit,S)]
      effect <- merge(base,estimated,by="unit",allow.cartesian=TRUE)
      changes[[tag]] <- effect[,.(cls,unit,share_effect,S,effect=share_effect+S,
                                  system=tissue,mark=assay,method=method)]
    }
  }
  unit_effect <- rbindlist(changes)
  unit_offset <- rbindlist(offsets)
  by_method <- unit_offset[,.(mean=mean(S),std=sd(S),min=min(S),max=max(S),count=.N),by=.(system,mark,method)]
  # Each unit has one vote. Multiple libraries collected together are
  # averaged within genotype before taking a date's contrast.
  class_table <- dcast(unit_effect,system+mark+method~cls,value.var="effect",fun.aggregate=mean,fill=NA_real_)
  write_precise(unit_offset,file.path(root,paste0("genotype_offsets_by_unit",suffix,".tsv")))
  write_precise(by_method,file.path(root,paste0("genotype_offsets_summary",suffix,".tsv")))
  write_precise(unit_effect,file.path(root,paste0("class_effects_by_unit",suffix,".tsv")))
  write_precise(class_table,file.path(root,paste0("class_effects_summary",suffix,".tsv")))
  cat(mode,nrow(unit_effect),"class and unit contrasts,",nrow(unit_offset),"offsets\n")
  if (mode=="main") print(class_table[system=="adult" & mark=="H2AK119ub",
                            .(method,active,me3_only,quiet,hox,ov_up,ov_down)])
}

# 24nk.3  Separate the two corrections at the point where they can matter ----
# Restrict the comparison to the two lab methods, including unchanged
# controls. All other methods see identical data in these branches.
compare <- function(suffix) {
  data <- fread(file.path(root,paste0("class_effects_by_unit",suffix,".tsv")),
                colClasses=list(character="unit"))
  data[method %in% c("M2a_lab_tracks","M2b_lab_rule_fragments"),
       .(system,mark,method,unit,cls,effect)]
}
original <- compare("")
consequences <- rbindlist(lapply(c("rounding","registered","combined"),function(name) {
  a <- merge(original,compare(versions[[name]]),by=c("system","mark","method","unit","cls"),
             suffixes=c("_before","_after"),all=TRUE)
  a[,.(change=name,system,mark,method,unit,cls,effect_before,effect_after,
         difference=effect_after-effect_before,changed_sign=sign(effect_before)!=sign(effect_after))]
}))
print(consequences[,.(n=.N,largest=max(abs(difference)),different_sign=sum(changed_sign)),by=.(change,method)])
write_precise(consequences,file.path(root,"scale_corrections.tsv"))
cat("Saved all class effects in",root,"\n")

