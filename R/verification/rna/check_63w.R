# From research/R   Rscript verification/rna/check_63w.R
source("verification/rna/retention_checks.R")
source("shared/precision.R")
prior <- file.path(study,"verify")
copies <- read_tsv(tables,"adult_z_reads")
cases <- subset(copies,startsWith(library,"H2AZ_"))
text <- with(cases,sprintf("%s core_any_mapq=%d flankB_q30=%d",library,core_any_mapq,flankB_q30))
stopifnot(identical(text,readLines(file.path(prior,"v_h2az_adult_ctrl.log"))))
target <- copies[grepl("ctrl5|ctrl_5_late",copies$library),]
stopifnot(all(target$core_any_mapq==0L),identical(target$flankB_q30,c(72L,75L)))
check <- read_tsv(tables,"adult_z_reference")
# The text's no-change assertion failed. In the first archived model
# iteration Ctrl5 was included. Only this group-specific exclusion can
# affect adult H2A.Z. Check each affected and unaffected library directly.
initial_round <- subset(read_tsv(original,"round0"),group=="H2AZ|adult|counts")
final_round <- subset(read_tsv(original,"round1"),group=="H2AZ|adult|counts")
detail <- read_tsv(file.path(chapter,"corrected"),"z_reference_detail")
changes <- check$library[check$exclude_verdict!=check$include_verdict]
stopifnot(setequal(changes,c("H2AZ_adult_mut2","H2AZ_adult_mut5")))
comparisons <- list()
for (policy in c("included","excluded")) {
  historical <- if (policy=="included") initial_round else final_round
  current <- detail[detail$policy==policy,]
  roots <- grep("_(lo|hi)$",names(historical),value=TRUE)
  comparisons[[policy]] <- retention_check(current,historical,policy,root_fields=roots)
}
write_checks(do.call(rbind,comparisons),"verification/rna/63w2.tsv")
historical <- file.path(chapter,"historical")
probability <- read_tsv(tables,"zero_probability")
stopifnot(round(probability$probability_binomial[1],3)==.006,round(probability$probability_poisson[2],2)==.06)
transitions <- read_tsv(tables,"class_transitions")
stopifnot(sum(transitions$n)==154,sum(transitions$n[transitions$original==transitions$halved])==100,
          sum(transitions$n[transitions$halved=="control_level" | transitions$halved=="mutant_level"])==99)
profile <- read_tsv(file.path(chapter,"profiles"),"assignment_evidence")
summary <- table(profile$chr19==profile$mark,profile$chr11==profile$mark)
print(summary)
stopifnot(nrow(profile)==27L,sum(profile$chr19==profile$mark)==25L,sum(profile$chr11==profile$mark)==24L)
older <- read_tsv(tables,"atac_proxy")
stopifnot(all(round(older$value,1)==c(.1,.2,.5)),round(older$lo[3],2)==.12,round(older$hi[3],2)==.78)
yields <- read_tsv(tables,"fastq_yield")
stopifnot(identical(round(yields$million_pairs_per_GB[1:2],1),c(13.6,13.5)),
          round(yields$predicted_pairs[3]/1e6,1)==46.3)
# The profile probe recorded 50 bp intensity units. The first read-overlap
# bin comparison used two contiguous flanks; verify any double counted
# records when Ldist and prom were queried independently instead.
split <- subset(read_tsv(tables,"bam_counts"),startsWith(library,"RING1B_"))
initial <- read_tsv(file.path(chapter,"initial"),"ring1b_reads")
first <- initial[match(basename(split$path),initial$bam),]
boundary <- data.frame(library=split$library,continuous=first$q30_flank,
    split=split$read_Ldist+split$read_prom+split$read_R)
boundary$additional <- boundary$split-boundary$continuous
print(boundary)
write_precise(boundary,"verification/rna/63w_split.tsv")
new <- read_tsv(tables,"dispersion")
d <- read_tsv(historical,"genotype_chromatin_full")
fit <- vapply(seq_len(nrow(new)),function(i) {
  part <- d[d$group==new$group[i] & d$label==new$label[i],]
  reference <- part[[paste0("flank_",new$flank[i])]]
  model <- glm(cbind(part$core,reference)~1,family=quasibinomial())
  sum(residuals(model,type="pearson")^2)/df.residual(model)
},0)
stopifnot(all(abs(fit-new$dispersion)<1e-6))
counts <- data.frame(measure=c("unchanged_when_halved","control_or_mutant_level_when_halved",
   "other_chr19_assignments_matching","other_chr11_assignments_matching","positive_marker_windows",
   "single_ATAC_junction","ctrl5_binomial_zero","ctrl5_poisson_half_zero"),
  value=c(with(transitions,sum(n[original==halved])),
          with(transitions,sum(n[halved %in% c("control_level","mutant_level")])),
          sum(profile$chr19==profile$mark),sum(profile$chr11==profile$mark),
          sum(read_tsv(tables,"atac_ranges")$inside),
          sum(read_tsv(tables,"loxp_sequences")$recombined),
          probability$probability_binomial[1],probability$probability_poisson[2]))
print(counts)
write_precise(counts,"verification/rna/63w.tsv")
