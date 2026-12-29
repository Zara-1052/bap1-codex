# 97_contact_discussion/section_97d12_meeting_values.R
# Which denominators and units go with each claim about contacts?
# Slides 9, 11, 21 and 29 and HTML 18–20, 25–26 and 36–37.
# Unit is one displayed estimate, count, limit or analysis setting.
# Inputs are the tables from 97d01–11.
# Output is 97_contact_discussion/tables/meeting_values.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d12_meeting_values.R

source("shared/precision.R")
tables <- "97_contact_discussion/tables"
read <- function(name) read.delim(file.path(tables,paste0(name,".tsv")))
reported <- list()

# 1. Preserve the distinction between covariance at 3,020 genes and
# predictive performance on positions with external reference data.
covariance <- read("covariance")
models <- read("prediction_gain")
libraries <- read("RNA_libraries")
gain <- subset(models,level=="within" & test=="external_ac" & outcome %in% c("T1","T2"))
reported$gene <- c(genes=unique(covariance$genes),bins=unique(covariance$bins),
  share_percent=covariance$percent_between[covariance$mark=="F"],
  total_percent=covariance$percent_between[covariance$mark=="T"],
  kb=5,libraries=nrow(libraries),prediction_genes=unique(models$genes),
  batch1_percent=gain$percentage_points[gain$outcome=="T1"],
  batch2_percent=gain$percentage_points[gain$outcome=="T2"])

# 2. Three different gene counts describe three different selections.
# The presentation uses a positive gap for better agreement within the gene.
# The two target codes are literal F and T, which base R can parse as logical.
ranks <- read.delim(file.path(tables,"partner_ranks.tsv"),colClasses=c(target="character"))
ranks <- subset(ranks,assignment=="pooled")
stopifnot(setequal(ranks$target,c("F","T")))
p13 <- subset(ranks,group=="other")
shared <- subset(ranks,group=="all_four")
reference <- subset(read("reference_effects"),target=="F-T")
reported$partner <- c(rows=unique(p13$rows),genes=unique(p13$genes),
  F_same=p13$rho_same[p13$target=="F"],F_other=p13$rho_other[p13$target=="F"],
  T_same=p13$rho_same[p13$target=="T"],T_other=p13$rho_other[p13$target=="T"],
  threshold_fold=1.5,strict_rows=unique(shared$rows),strict_genes=unique(shared$genes),
  strict_F=shared$rho_gap[shared$target=="F"],strict_T=shared$rho_gap[shared$target=="T"],
  strict_percent=shared$percent_closer[shared$target=="F"])
reported$references <- c(genes=unique(reference$genes),
  setNames(reference$value,reference$model),
  lower=reference$lo[reference$model=="external"],upper=reference$hi[reference$model=="external"])

# 3. The percentages in the talk describe declines. The analysis keeps
# mutant minus control, which is negative for these four contact ratios.
hubs <- read("strong_windows")
effects <- subset(read("distance"),band %in% c("long","trans"))
sample_size <- unique(effects$mutants)
stopifnot(all(effects$separated),all(effects$controls==sample_size))
reported$distance <- c(windows=nrow(hubs),all_bins=unique(hubs$eligible_bins),
  kb=unique(hubs$end-hubs$start)/1e3,screen_percent=.5,minimum_Mb=3,
  minimum_two_sided=2/choose(2*sample_size,sample_size))
for(i in seq_len(nrow(effects))) {
  row <- effects[i, ]
  name <- paste(row$comparison,row$band,sep="_")
  reported[[name]] <- c(control=row$control,mutant=row$mutant,decline_percent= -row$pct)
}
loops <- subset(read("loop_shares"),version=="lab")
short <- subset(read("short_effects"),version=="lab")
dna <- subset(read("strong_DNA_changes"),panel=="multimodal" & field=="adult_T")
reported$near <- c(both_stronger=loops$both_stronger,stronger=loops$stronger,both_top=loops$both_top,
  P13_pairs=unique(short$pairs),enrichment_percent=short$pct[short$metric=="enrichment"],
  preference_percent=short$pct[short$metric=="preference"],
  lower=short$pct_lo[short$metric=="preference"],upper=short$pct_hi[short$metric=="preference"],
  DNA_windows=dna$n,points=dna$mean,DNA_lower=dna$genome_lo,DNA_upper=dna$genome_hi)

# 4. Compare geometry only within the appropriate panel and test family.
# The 72-direction check excludes the 24 loop tests. A sign change in
# the latter family occurs in a different cell from the change of call.
finest <- data.table::fread(file.path(tables,"finest_choices.tsv.gz"))
prevalence <- subset(read("A_prevalence"),geometry=="full")
signs <- read("panel_directions")
changes <- read("overlap_changes")
annotated <- subset(signs,geometry=="annotation")
full <- subset(signs,geometry=="full")
matched <- merge(annotated,full,by=c("stage","query","target"))
reported$panels <- c(finest=nrow(finest),same_direction=sum(sign(matched$log2OR.x)==sign(matched$log2OR.y)),
  hits=prevalence$n_A,gains=prevalence$n,other_hits=prevalence$other_A,other_n=prevalence$other_n)
widths <- read("peak_widths")
loss <- read("loop_overlap")
reported$widths <- c(tested=nrow(widths),at_401=sum(widths$summit_bp==401),
  summit_bp=median(widths$summit_bp),full_bp=median(widths$full_bp),
  comparisons=nrow(changes),changed=sum(changes$call_changed),threshold=.05)
for (shape in c("annotation","full")) {
  row <- loss[loss$geometry==shape, ]
  reported[[shape]] <- c(hits=row$hits,n=row$n,other_hits=row$other_hits,other_n=row$other_n,
                         log2OR=row$log2OR,q=row$adj)
}

# 5. Every detected RING1B pair contributes to one disjoint category and
# to the union. A high weaker fraction in the union cannot identify the
# underlying fraction for contacts that were never selected.
detected <- read("detection_groups")
for(i in seq_len(nrow(detected))) {
  row <- detected[i, ]
  reported[[row$selection]] <- c(weaker=row$weaker,selected=row$n,percent=row$percent)
}
values <- do.call(rbind,lapply(names(reported),function(name) {
  data.frame(topic=name,quantity=names(reported[[name]]),value=unname(reported[[name]]))
}))
stopifnot(!anyDuplicated(values[c("topic","quantity")]),!anyNA(values))
print(subset(values,topic %in% c("partner","references","distance","near")))
write_precise(values,file.path(tables,"meeting_values.tsv"))
cat(nrow(values),"explicitly labeled estimates and settings saved under",tables,"\n")
