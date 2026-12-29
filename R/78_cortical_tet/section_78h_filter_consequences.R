# 78_cortical_tet/section_78h_filter_consequences.R
# Does testing probe uniqueness after mapping quality change the transfer result?
# Unit: an array probe, a membership decision or one sample-level comparison.
# Inputs: both versions saved in 78b–g.
# Outputs: 78_cortical_tet/tables/{added_probes,identity_changes,regional_changes,
# tail_changes,changed_members,estimate_changes,baseline_changes}.tsv.gz
# and inference_summary.tsv
# Working directory: research/R
# Rscript 78_cortical_tet/section_78h_filter_consequences.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/array_inputs.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
old <- array_path("historical")
new <- array_path("documented")
first <- array_probes("historical")
current <- array_probes("documented")
read_table <- function(folder,file) data.table::fread(file.path(folder,file),data.table=FALSE,na.strings="NA")
save_table <- function(x,label) write_precise(x,file.path(array_tables,paste0(label,".tsv.gz")))

# 1. Identify all restored probes, and make sure no earlier probe
# disappears. Use an exact ID match when comparing ranks because
# old row numbers now point to different genomic sites.
j <- match(first$Probe_ID,current$Probe_ID)
stopifnot(!anyNA(j),!anyDuplicated(j),!is.unsorted(j))
added <- anti_join(current,first,by="Probe_ID")
print(added[c("Probe_ID","chrom","start","type")])
save_table(added,"added_probes")
identity <- inner_join(read_table(old,"eligible_samples.tsv"),read_table(new,"eligible_samples.tsv"),
     by="processed",relationship="one-to-one",suffix=c("_old","_new")) %>%
     mutate(changed_identity=raw_old!=raw_new,changed_use=reason_old!=reason_new,
            change_r=centered_r_new-centered_r_old)
print(count(identity,changed_identity,changed_use))
save_table(identity,"identity_changes")

# 2. A region group can gain a directly added probe. A training
# fifth can also change membership indirectly when a new quantile
# or stratum size alters the ranking of previously eligible probes.
base <- readRDS(file.path(old,"region_masks.rds"))
after <- readRDS(file.path(new,"region_masks.rds"))
groups <- bind_rows(lapply(names(base),function(group) {
  a <- base[[group]]
  b <- after[[group]]
  stopifnot(identical(a,b[j]))
  data.frame(group,old=sum(a),new=sum(b),added=sum(b)-sum(a))
}))
print(filter(groups,added>0))
save_table(groups,"regional_changes")
members <- changes <- list()
for (study in c("original","chip")) {
  left <- readRDS(file.path(old,paste0(study,"_selection.rds")))
  right <- readRDS(file.path(new,paste0(study,"_selection.rds")))
  stopifnot(setequal(names(left$assignments),names(right$assignments)))
  for (key in names(left$assignments)) {
    previous <- integer(nrow(current))
    previous[j] <- left$assignments[[key]]
    updated <- right$assignments[[key]]
    decoded <- strsplit(key,".",fixed=TRUE)[[1]]
    stratum <- paste(decoded[c(1:2,5)],collapse=".")
    levels <- rep(NA_integer_,nrow(current))
    levels[j] <- left$masks[[stratum]]
    current_levels <- right$masks[[stratum]]
    where <- which(sign(previous)!=sign(updated))
    changes[[key]] <- data.frame(key,n_old=sum(previous<0),n_new=sum(updated<0),
             changed_bin=sum(levels[j]!=current_levels[j]),
             new_probe_selected=sum(is.na(levels) & updated!=0),
             old_probe_switched=sum(!is.na(levels[where])),different_tail=length(where))
    if (length(where)) members[[key]] <- data.frame(key,current[where,c("Probe_ID","chrom","start")],
              stratum_old=levels[where],stratum_new=current_levels[where],
              assignment_old=previous[where],assignment_new=updated[where])
  }
}
counts <- bind_rows(changes)
print(head(arrange(counts,desc(different_tail))))
save_table(counts,"tail_changes")
save_table(bind_rows(members),"changed_members")

# 3. Check the point estimate, uncertainty and direction of every
# regional mean, original alternating split and disjoint-chip test.
# A row that crosses zero is a sensitivity of this contrast. These
# are nominal t intervals over samples in an exploratory comparison.
compare <- function(file,keys,section) {
  a <- read_table(old,file)
  b <- read_table(new,file)
  standardize <- function(x) {
    if ("n_each" %in% names(x)) names(x)[names(x)=="n_each"] <- "n"
    if ("lower" %in% names(x)) x <- rename(x,lo=lower,hi=upper)
    select(x,all_of(keys),n,effect,lo,hi)
  }
  x <- full_join(standardize(a),standardize(b),by=keys,relationship="one-to-one",suffix=c("_old","_new"))
  stopifnot(!anyNA(x))
  mutate(x,analysis=section,delta=effect_new-effect_old,delta_lo=lo_new-lo_old,delta_hi=hi_new-hi_old,
         direction=sign(effect_old)!=sign(effect_new),
         excludes_old=lo_old*hi_old>0,excludes_new=lo_new*hi_new>0,
         decision=excludes_old!=excludes_new)
}
region <- compare("cortex_groups.tsv.gz",c("group","assay","mark"),"regions")
alternating <- compare("cortex_transfer.tsv.gz",
          c("test_fold","train_score","subset","match","assay","mark"),"original")
held <- compare("array_heldout.tsv",c("test_fold","train_score","match","assay","mark"),"chip")
effects <- bind_rows(region,alternating,held)
balance <- inner_join(read_table(old,"cortex_balance.tsv"),read_table(new,"cortex_balance.tsv"),
            by=c("test_fold","train_score","subset","match","selection"),relationship="one-to-one",
            suffix=c("_old","_new"))
summary <- effects %>% group_by(analysis) %>% summarise(comparisons=n(),max_point=max(abs(delta)),
    max_lower=max(abs(delta_lo)),max_upper=max(abs(delta_hi)),direction_changes=sum(direction),
    interval_changes=sum(decision),.groups="drop")
print(as.data.frame(summary))
print(filter(held,match=="controls",mark=="h",train_score=="AK") %>%
             select(test_fold,assay,n_old,n_new,effect_old,effect_new,delta,decision))
print(filter(effects,decision | direction) %>% head())
save_table(effects,"estimate_changes")
save_table(balance,"baseline_changes")
write_precise(summary,file.path(array_tables,"inference_summary.tsv"))
cat("Probe membership and response changes saved in",array_tables,"\n")
