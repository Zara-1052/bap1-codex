# 29_joint/section_29j06_gain_rates.R
# How often does the high-early, low-K36 profile locate an acquired H3K27me3 peak?
# Unit    an eligible adult H2AK119ub gain, classified using the frozen training tertiles
# Inputs  29j01–02 site assignments, 03b summit heights and 29k12 peak-count alternatives
# Outputs 29_joint/tables/ event_rates.tsv, event_chromosomes.tsv, acquired_peaks.tsv and analysis-specific memberships
# From research/R in mariner_env run
# Rscript 29_joint/section_29j06_gain_rates.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("29_polycomb/event_rates.R")
source("29_k36/colocated_signals.R")
out <- joint_root
d <- joint_sites()
broad <- readRDS(file.path(out,"broad_relative.rds"))
files <- anchor_paths()
endpoints <- c(consensus="relative_new",above_p10="cross",both_halves_p10="cross_both",above_one="GT1",
               above_half="GT05",both_halves_positive="positive_both")

# 29j06.1  Keep event capture distinct from the rate within a group ----
# A 41/54 capture fraction can coexist with relatively few events
# among the selected sites. Compare each rate with all other sites,
# resampling chromosomes. Use every ordered sample when k is five.
high <- d$early==3L & d$k36==1L
print(table(joint_class=high,new_me3=d$relative_new))
comparison <- event_comparison(d$chrom,high,d$relative_new,"consensus","all")
print(comparison)
rates <- function(x,group) {
  upper <- x$early==3L & x$k36==1L
  results <- lapply(names(endpoints),function(label)
    event_comparison(x$chrom,upper,x[[endpoints[label]]],label,group))
  known <- x$old_obs
  if (sum(known)>10L && any(upper[known]) && any(!upper[known]))
    results[[length(results)+1L]] <- event_comparison(x$chrom[known],upper[known],x$old_gains[known],
                                                       "old_ac_significant",group)
  rbindlist(results)
}
members <- rows <- counts <- list()
for (scope in c("training","holdout","all")) {
  x <- joint_sites(scope)
  classified <- fread(file.path(out,paste0("joint_sites_",scope,".tsv.gz")))
  stopifnot(identical(classified$landmark,x$landmark),all(x$early==classified$early),
            all(x$k36==classified$k36))
  x[,case:=early==3L & k36==1L]
  rows[[scope]] <- rates(x,scope)
  counts[[scope]] <- x[,.(n=.N,n_case=sum(case),events_case=sum(relative_new & case),
    events_other=sum(relative_new & !case),p10_case=sum(cross & case),p10_other=sum(cross & !case)),by=chrom]
  members[[scope]] <- x[,.(landmark,case)]
}
chromosomes <- rbindlist(counts,idcol="scope")
write_precise(chromosomes,file.path(out,"event_chromosomes.tsv"))

# 29j06.2  Widen the me3 exclusion and the event window together ----
# Overlap means at least one base shared with the consensus. The
# center-only population remains the principal comparison.
reference <- read_intervals(files["epi_me3"])
mutant <- read_intervals(files["epi_me3_mut"])
for (width in c(401L,1001L,4001L,10001L)) {
  region <- centered_region(d,(width-1L)%/%2L)
  keep <- touching(region,reference)==0L
  event <- touching(region,mutant)>0L
  name <- as.character(width)
  rows[[name]] <- event_comparison(d$chrom[keep],high[keep],event[keep],"mutant_consensus_at_window",name)
  members[[name]] <- data.table(landmark=d$landmark[keep],case=high[keep])
}

# 29j06.3  Require alternate sources of activity or remove clustered regions ----
# Keep the original thresholds. Changing the eligible set should not
# also move the decision about what constitutes a high or low response.
gain <- broad$direction=="gain" & !broad$epi_me3
sets <- list(broad_active=broad[gain & epi_ac],independent_ac=broad[gain & normal_ac],
     public_ac=broad[gain & ext_ac_P60==2L],active_hmm=broad[gain & (wt_active_enh | wt_active_prom)],
     independent_DHS=broad[gain & ext_dhs_P60>=2L],no_chr13=d[chrom!="chr13"],no_wide=d[width<=10000L],
     promoter=d[tss_dist<=2000L],distal=d[tss_dist>2000L & !cgi],no_CGI=d[cgi==FALSE],
     no_P12_peak=d[P12_me3==FALSE],acetylation_loss=d[ac_loss==TRUE],
     no_me3_10k=d[touching(centered_region(d,10000L),reference)==0L])
ordered <- copy(d)[order(-ac_c,center)]
ordered[,bin:=center%/%25000L]
sets$one_per_bin <- unique(ordered,by=c("chrom","bin"))
neighbors <- touching(centered_region(d,4000L),centered_region(broad[direction=="gain"],0L))
sets$isolated <- d[neighbors==1L]
sets$any_gain <- broad[gain]
sets$nonactive_gain <- broad[gain & !epi_ac]
for (name in names(sets)) {
  x <- sets[[name]]
  rows[[name]] <- rates(x,name)
  members[[name]] <- x[,.(landmark,case=early==3L & k36==1L)]
}

# 29j06.4  Redefine each mark while keeping the other mark fixed ----
# These are new score-specific tertiles, learned over the combined
# population. Do not replace the frozen primary definition with them.
counts <- readRDS("29_k36/tables/count_positions.rds")
index <- match(d$landmark,counts$landmark)
stopifnot(!anyNA(index),all(counts$start[index]==d$center-2000L))
local <- as.data.table(read_panel("ub","local"))
scales <- same_interval(local[match(d$row,row)])
scores <- list(P12first=d$e_me3_a_d,P12second=d$e_me3_b_d,including_S8=scales$k36me2_all_d,
              rank=scales$k36me2_rank,ratio=scales$k36me2_ratio,
              summit_counts=counts$k36me2_nos8_ratio[index],full_counts=counts$k36me2full_nos8_ratio[index])
for (name in names(scores)) {
  score <- scores[[name]]
  keep <- is.finite(score)
  if (startsWith(name,"P12")) {
    chosen <- score>=quantile(score,2/3) & d$k36==1L
  } else {
    chosen <- score<=quantile(score,1/3,na.rm=TRUE) & d$early==3L
  }
  events <- c("relative_new","cross","GT1")
  rows[[name]] <- rbindlist(lapply(events,function(k)
    event_comparison(d$chrom[keep],chosen[keep],d[[k]][keep],k,name)))
  members[[name]] <- data.table(landmark=d$landmark[keep],case=chosen[keep])
}
results <- rbindlist(rows)
print(results[endpoint=="consensus",.(subset,n_case,events_case,n_other,events_other,rr,rr_lo,rr_hi)])
write_precise(results,file.path(out,"event_rates.tsv"))
fwrite(rbindlist(members,idcol="subset"),file.path(out,"event_memberships.tsv.gz"),sep="\t")

# 29j06.5  Locate every acquired site before assigning a candidate gene ----
# A site can lie in several genes. A nearest start can belong to a
# different gene than any gene whose body contains that site.
acquired <- d[relative_new==TRUE]
acquired[,joint:=early==3L & k36==1L]
genes <- m25()
for (i in seq_len(nrow(acquired))) {
  g <- genes[chrom==acquired$chrom[i]]
  center <- acquired$center[i]
  body <- g$name[g$start<=center & g$end>center]
  nearest <- which.min(abs(g$tss-center))
  acquired[i,c("body_names","nearest_name","nearest_bp"):=list(paste(sort(body,method="radix"),collapse=","),
             g$name[nearest],abs(g$tss[nearest]-center))]
}
fields <- c("landmark","chrom","center","held","body_names","nearest_name","nearest_bp","joint","early","k36",
      "e_me3_d","me3_d","ref_ctrl","ref_mut","ub_d","ac_d","atac_d","ring_d","k36me2_d","k36me3_d","rna_cov_change",
      "pc_d","sum_d","hmc_d","cgi","cross","cross_both")
setorder(acquired,chrom,center)
print(head(acquired[,.(landmark,chrom,center,body_names,nearest_name,nearest_bp,joint)]))
write_precise(acquired[,..fields],file.path(out,"acquired_peaks.tsv"))
cat("Saved all event comparisons and",nrow(acquired),"new me3 sites in",out,"\n")
