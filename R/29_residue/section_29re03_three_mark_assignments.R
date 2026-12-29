# 29_residue/section_29re03_three_mark_assignments.R
# Which sites show opposing H3K36me2 changes while both H3K27me1 and H3K36me3 decline?
# Unit    one active site in each nomination and its reserved check
# Inputs  29re02 marker arrays and 144 disjoint library assignments
# Outputs 29_residue/tables/ first counts, illustrated assignments, site histories and gene rows by analysis stage
# From research/R in mariner_env run
# Rscript 29_residue/section_29re03_three_mark_assignments.R

library(data.table)
setDTthreads(1L)
source("29_residue/three_mark_inputs.R")
out <- residue_root
measured <- readRDS(file.path(out,"marker_arrays.rds"))
sites <- measured$sites
plans <- measured$plans
arms <- c(residue_arms,"other")

# 29re03.1  Work through the first assignment before pooling any weights ----
# The first two-pair H3K27me1 selection uses indices 1 and 3.
# A separate male and female pair select H3K36me2 and H3K36me3.
# Both K36 assays reserve indices 3 and 6 for confirmation.
print(assignment_key(1L,plans[[1L]]))
first <- split_measurements(measured,plans[[1L]])
loss <- first$use_me1 < -.25 & first$use_tri < -.1
higher <- loss & first$use_k>.1
lower <- loss & first$use_k < -.1
held <- three_groups(first$held_me1,first$held_tri,first$held_k,cuts$nominal)
stopifnot(!any(higher & lower))
print(table(nominated=fifelse(higher,"higher",fifelse(lower,"lower","other")),checked=held))
selected <- which(higher & held=="higher" & sites$in_760==1L)
print(head(cbind(sites[selected,.(gene,landmark,chrom,center)],first[selected,1:7])))

# 29re03.2  Keep directional agreement distinct from recrossing a threshold ----
# Requiring the same signs is weaker than confirming the full
# nominal thresholds. A third definition doubles both limits.
labels <- list()
summary <- list()
sign_check <- three_groups(first$held_me1,first$held_tri,first$held_k,cuts$sign)
for (cut_name in names(cuts)) {
  cutoffs <- cuts[[cut_name]]
  assigned <- three_groups(first$use_me1,first$use_tri,first$use_k,cutoffs)
  verified <- three_groups(first$held_me1,first$held_tri,first$held_k,cutoffs)
  labels[[cut_name]] <- assigned
  labels[[paste0(cut_name,"_held")]] <- verified
  for (arm in arms) {
    i <- which(assigned==arm)
    record <- data.table(cut=cut_name,arm=arm,n=length(i),
        reselected=if (arm=="other") NA_integer_ else sum(verified[i]==arm),
        repeated_direction=if (arm=="other") NA_integer_ else sum(sign_check[i]==arm))
    calls <- lapply(sites[i,..outcomes],sum)
    summary[[length(summary)+1L]] <- cbind(record,as.data.table(calls))
  }
}
counts <- rbindlist(summary)
print(counts[cut=="nominal",.(arm,n,reselected,repeated_direction,gain,loss,new_site,below)])

# 29re03.3  Count assignments and independent checks for each site ----
# Rotations reuse animals. Their frequencies diagnose sensitivity
# to a split and do not increase the sample size.
history <- lapply(plans,function(plan) {
  z <- split_measurements(measured,plan)
  nominate <- three_groups(z$use_me1,z$use_tri,z$use_k,cuts$nominal)
  strict <- three_groups(z$held_me1,z$held_tri,z$held_k,cuts$nominal)
  direction <- three_groups(z$held_me1,z$held_tri,z$held_k,cuts$sign)
  cbind(nominate=match(nominate,arms),strict=match(strict,arms),direction=match(direction,arms))
})
codes <- simplify2array(history)
stopifnot(all((codes[,1,1]==1L)==higher),all((codes[,1,1]==2L)==lower))
for (index in 1:2) {
  key <- residue_arms[index]
  hit <- codes[,1L,]==index
  sites[,(paste0("assigned_",key)):=rowSums(hit)]
  sites[,(paste0("verified_",key)):=rowSums(hit & codes[,2L,]==index)]
  sites[,(paste0("verified_direction_",key)):=rowSums(hit & codes[,3L,]==index)]
}
stopifnot(all(sites[,verified_higher+verified_lower<=length(plans)]))
saveRDS(list(landmark=sites$landmark,labels=arms,codes=codes),file.path(out,"nominal_labels.rds"))

# 29re03.4  Keep the original and extra count covariates traceable ----
# The direct-count extension changes only the adjustment, never
# which marker observations nominate a site.
for (phase in periods) {
  prefix <- file.path(out,paste0("residue_",phase,"_"))
  control <- measured$base
  if (phase=="ub") control <- cbind(control,measured$extra)
  initial <- cbind(control,first)
  illustration <- cbind(sites[,.(landmark,chrom,center,gene,in_760)],initial,
                        sites[,..outcomes],as.data.table(labels))
  stopifnot(identical(initial$hidden,sites$hidden))
  all <- cbind(sites,initial[,!"hidden"])
  stopifnot(!anyDuplicated(names(all)))
  all[,profile_all:=three_groups(all_me1,all_tri,all_k,cuts$nominal)]
  write_precise(counts,paste0(prefix,"first_counts.tsv"))
  write_precise(illustration,paste0(prefix,"illustration.tsv.gz"))
  write_precise(all,paste0(prefix,"sites.tsv.gz"))
  write_precise(all[in_760==1L],paste0(prefix,"genes.tsv"))
  cat(phase,nrow(all),"sites,",sum(all$in_760),"genes in",out,"\n")
}
