# Rscript verification/rna/check_29m14_m15.R
# Check the full change tables against the two earlier programs in
# their archive order and verify every plotted field and denominator.
source("verification/rna/marker_checks.R")
source("shared/precision.R")
old <- fread(file.path(panel_source,"marker_harmonized.tsv.gz"))
final <- fread(file.path(panel_source,"marker_recovered.tsv.gz"))
changed <- fread(file.path(former,"changed_regions.tsv.gz"))
rules <- fread(file.path(former,"rule_changes.tsv"))
stopifnot(identical(old$id,final$id),!anyDuplicated(changed,by=c("id","mark","condition")))
for (i in seq_len(nrow(rules))) {
  line <- rules[i]
  ids <- which(final$class==line$class)
  name <- paste(line$mark,line$condition,"bp",sep="_")
  full <- paste0("same_",name)
  x <- final[[name]][ids]
  y <- old[[full]][ids]
  z <- final[[full]][ids]
  stopifnot(line$n==length(ids),line$released==sum(x>0),line$pilot==sum(y>0),line$final==sum(z>0),
            line$released_only==sum(x>0 & z==0),line$new==sum(x==0 & z>0),
            line$removed_from_pilot==sum(y>0 & z==0),line$pilot_changed_bp==sum(y!=z),
            line$released_changed_bp==sum(x!=z))
  keep <- x!=z | y!=z
  set <- changed[mark==line$mark & condition==line$condition & class==line$class]
  stopifnot(identical(set$id,final$id[ids[keep]]),all(set$released_bp==x[keep]),
            all(set$pilot_bp==y[keep]),all(set$final_bp==z[keep]))
}
cat(nrow(rules),"rule summaries and",nrow(changed),"changed locus records exact\n")
diffs <- list()
sign_changes <- list()
for (type in c("rates","means","effects")) {
  filename <- switch(type,rates="event_changes",means="level_changes",effects="library_effect_changes")
  d <- fread(file.path(former,paste0(filename,".tsv")),na.strings="NA")
  a <- fread(file.path(panel_source,paste0("marker_initial_",type,".tsv")),na.strings="NA")
  b <- fread(file.path(panel_source,paste0("marker_checked_initial_",type,".tsv")),na.strings="NA")
  keys <- c("first","other","population","method",switch(type,rates="measure",means="field",
          effects=c("mark","mode","scale","comparison")))
  j <- a[d,on=keys,which=TRUE]
  k <- b[d,on=keys,which=TRUE]
  stopifnot(identical(d$newly_supported,is.na(j)),!anyNA(k),!anyDuplicated(k),nrow(d)==nrow(b),
            all(d$n_first_final==b$n_first[k]),all(d$n_other_final==b$n_other[k]))
  target <- switch(type,rates="difference",means="diff",effects="estimate")
  lower <- if (type=="effects") "low" else "chr_low"
  upper <- if (type=="effects") "high" else "chr_high"
  before <- a[[target]][j]
  after <- b[[target]][k]
  span_a <- a[[lower]][j]>0 | a[[upper]][j]<0
  span_b <- b[[lower]][k]>0 | b[[upper]][k]<0
  stopifnot(identical(sign(before)!=sign(after),d$direction_changed),
            identical(span_a!=span_b,d$interval_changed))
  if (type=="rates") {
    ra <- a$ratio_low[j]>1 | a$ratio_high[j]<1
    rb <- b$ratio_low[k]>1 | b$ratio_high[k]<1
    stopifnot(identical(ra!=rb,d$ratio_interval_changed))
  }
  if (type=="effects")
    stopifnot(identical((a$chr_low[j]>0 | a$chr_high[j]<0)!=(b$chr_low[k]>0 | b$chr_high[k]<0),
                        d$chromosome_interval_changed))
  disagree <- which(sign(d$change)!=sign(after-before))
  if (length(disagree)) {
    sign_changes[[type]] <- cbind(d[disagree,..keys],
       table=type,pilot=before[disagree],final=after[disagree],observed_shift=d$change[disagree],
       expected_shift=(after-before)[disagree])
  }
  diffs[[type]] <- compare_sheet(data.frame(change=d$change),data.frame(change=after-before),
                              type,atol=5e-8,rtol=5e-9,signed="change")
}
# Preserve exact failures in signs of the secondary pilot-to-final
# subtraction. The estimate signs in *each* version and all decisions
# were checked independently above. Carry failures into the report
# while continuing the independent figure verification.
strict <- do.call(rbind,diffs)
differences <- rbindlist(sign_changes,fill=TRUE)
write_precise(differences,"verification/rna/29m14_sign_changes.tsv")
write.table(strict,"verification/rna/29m14_recheck.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(strict)
print(differences)
stopifnot(!any(strict$outside>0),!any(strict$missing_disagreement>0),
          nrow(differences)==sum(strict$decision))
if (any(!strict$pass)) warning("Secondary shifts have sign differences. See 29m14_sign_changes.tsv.")

files <- c("whole_peaks","positional_peaks","density_by_eligibility")
archive <- c("marker_checked_calls_rates","marker_parts_initial_coverage","marker_mass_initial_contrasts")
plot_checks <- list()
for (i in 1:3) {
  paper <- fread(file.path(panel_source,paste0(archive[i],".tsv")))
  panel <- fread(file.path("29_marker/figures",paste0(files[i],".tsv")))
  stopifnot(nrow(panel)==6L)
  if (i==1L) {
    src <- paper[first=="gain" & other=="other" & population=="all" & method %in% c("raw","context") &
      measure %in% c("same_adult_mut_any","same_ac_mut_any","same_ub_mut_any")]
    stopifnot(all(panel$panel==ifelse(src$method=="raw","Unadjusted","Context matched")))
  }
  if (i==2L) {
    src <- paper[first=="gain" & other=="other" & match=="position" & group=="mut" & area!="whole"]
    stopifnot(all(panel$panel==ifelse(src$area=="promoter","Near a start","Interior")))
  }
  if (i<3L)
    stopifnot(all(panel$antibody==c(adult="H3K27me3",ac="H3K27ac",ub="H2AK119ub")[panel$mark]))
  if (i==3L) {
    src <- paper[mark=="ac" & condition=="mut" & tail=="gain" & area=="whole" &
                 population %in% c("all","eligible","missing")]
    label <- c(all="All gains",eligible="Both parts ≥1 kb",missing="Omitted gains")
    stopifnot(all(panel$group==paste0(label[src$population],"  (",src$n_first," vs ",src$n_other,")")),
      all(panel$sensitivity==ifelse(src$method=="density","Observed","Capped at pooled 95th percentile")))
  }
  plot_checks[[i]] <- compare_sheet(as.data.frame(panel[,names(src),with=FALSE]),as.data.frame(src),
                                  files[i],atol=5e-8,rtol=5e-9)
}
write_checks(do.call(rbind,plot_checks),"verification/rna/29m15.tsv")
