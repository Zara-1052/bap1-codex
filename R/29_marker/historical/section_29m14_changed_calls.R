# 29_marker/historical/section_29m14_changed_calls.R
# How much changed between the preliminary comparison and the recovered one?
# Unit    An interval or a specific peak or abundance contrast in both versions.
# Inputs  29m03–08, 29m05a and 29m08a, including the failed first adjustments.
# Outputs 29_marker/historical/changed_regions.tsv.gz, rule_changes.tsv,
#         event_changes.tsv, level_changes.tsv and library_effect_changes.tsv.
# From research/R in mariner_env run
# Rscript 29_marker/historical/section_29m14_changed_calls.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_marker/historical"
tables <- "29_marker/tables"
initial <- fread(file.path(tables,"marker_harmonized.tsv.gz"),na.strings="NA")
common <- fread(file.path(tables,"marker_recovered.tsv.gz"),na.strings="NA")
stopifnot(identical(initial$id,common$id),identical(initial$class,common$class))

# 29m14.1  Separate replacing a released roster from filtering the full roster ----
# The two comparisons share the final column. The archived roster can
# differ between genotypes. The 150 bp pilot already uses all libraries.
details <- list()
for (tag in c("adult","ac","ub","ub4")) for (gt in c("ctrl","mut")) {
  lab <- paste(tag,gt,"bp",sep="_")
  full <- paste0("same_",lab)
  d <- common[,.(id,M25_gene,chrom,start,end,class)]
  d[,mark:=tag]
  d[,condition:=gt]
  d[,released_bp:=common[[lab]]]
  d[,pilot_bp:=initial[[full]]]
  d[,final_bp:=common[[full]]]
  stopifnot(all(d$final_bp<=d$pilot_bp))
  details[[lab]] <- d
}
long <- rbindlist(details)
changed <- long[released_bp!=final_bp | pilot_bp!=final_bp]
rules <- long[,.(n=.N,released=sum(released_bp>0L),pilot=sum(pilot_bp>0L),final=sum(final_bp>0L),
    released_only=sum(released_bp>0L & final_bp==0L),new=sum(released_bp==0L & final_bp>0L),
    removed_from_pilot=sum(pilot_bp>0L & final_bp==0L),
    pilot_changed_bp=sum(pilot_bp!=final_bp),released_changed_bp=sum(released_bp!=final_bp)),
    by=.(mark,condition,class)]
print(rules[mark=="ub"])
write_precise(changed,file.path(out,"changed_regions.tsv.gz"))
write_precise(rules,file.path(out,"rule_changes.tsv"))

# 29m14.2  Join like-for-like estimates without conditioning on eligibility ----
# Counts are outcomes of the selection rules. Matching on counts would
# drop the very comparisons changed by removing unresolved sequence.
compare_versions <- function(suffix,columns,point,lower,upper) {
  first <- fread(file.path(out,paste0("marker_initial_",suffix,".tsv")),na.strings="NA")
  final <- fread(file.path(tables,paste0("marker_checked_initial_",suffix,".tsv")),na.strings="NA")
  keys <- c("first","other","population","method",columns)
  stopifnot(!anyDuplicated(first,by=keys),!anyDuplicated(final,by=keys))
  y <- merge(first,final,by=keys,all=TRUE,suffixes=c("_pilot","_final"),sort=FALSE)
  stopifnot(!anyNA(y$n_first_final))
  y[,newly_supported:=is.na(n_first_pilot)]
  y[,change:=y[[paste0(point,"_final")]]-y[[paste0(point,"_pilot")]]]
  y[,direction_changed:=sign(y[[paste0(point,"_pilot")]])!=sign(y[[paste0(point,"_final")]])]
  excludes_zero <- function(label)
    y[[paste0(lower,label)]]>0 | y[[paste0(upper,label)]]<0
  y[,interval_changed:=excludes_zero("_pilot")!=excludes_zero("_final")]
  y
}
rates <- compare_versions("rates","measure","difference","chr_low","chr_high")
levels <- compare_versions("means","field","diff","chr_low","chr_high")
effects <- compare_versions("effects",c("mark","mode","scale","comparison"),"estimate","low","high")
rates[,ratio_interval_changed:=(ratio_low_pilot>1 | ratio_high_pilot<1)!=
                                 (ratio_low_final>1 | ratio_high_final<1)]
effects[,chromosome_interval_changed:=(chr_low_pilot>0 | chr_high_pilot<0)!=
                                         (chr_low_final>0 | chr_high_final<0)]
for (x in list(rates,levels,effects)) {
  print(x[,.(n=.N,newly_supported=sum(newly_supported),
      changed_direction=sum(direction_changed,na.rm=TRUE),changed_interval=sum(interval_changed,na.rm=TRUE),
      largest_change=max(abs(change),na.rm=TRUE))])
}
print(rates[first=="gain" & other=="other" & method=="context" & population=="all" &
      measure %in% c("same_adult_mut_any","same_ac_mut_any","same_ub_mut_any","same_mut_none"),
      .(measure,ratio_pilot,ratio_final,ratio_low_final,ratio_high_final)])
write_precise(rates,file.path(out,"event_changes.tsv"))
write_precise(levels,file.path(out,"level_changes.tsv"))
write_precise(effects,file.path(out,"library_effect_changes.tsv"))
cat("Saved every changed interval and all comparable or newly supported estimates in",out,"\n")
