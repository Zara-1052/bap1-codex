# 19_long_genes/section_19q_early_antibodies.R
# Do the early H2A.Zac and H2A.Zub panel differences depend on two suspected antibody identities?
# Unit    One gene or one weighted panel score per mutant or control library.
# Inputs  19e and 19f repeated with 02d recorded, exchanged and omitted tracks. See 63p.
# Outputs 19_long_genes/identity/{gene_effects,panel_effects,within_panel,age_interactions,changes}.tsv.gz.
# From research/R in mariner_env run   Rscript 19_long_genes/section_19q_early_antibodies.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/identity_effects.R")
out <- "19_long_genes/identity"
# After 19q2, set RNA_19_RESCALE=1 to compare the recalibrated profiles.
if (identical(Sys.getenv("RNA_19_RESCALE"),"1")) out <- file.path(out,"rescaled")
paths <- c(recorded="19_long_genes/tables",exchange=file.path(out,"exchange"),exclude=file.path(out,"exclude"))
tracks <- read.delim("02_chromatin_signals/identity/assignments.tsv")
marks <- c("zac","zub")
data.table::setDTthreads(1L)
print(subset(tracks,recorded!=exchange))

# 1. The physical track stays fixed. One sensitivity exchanges early
# antibody assignments. The other retains four controls and drops one
# mutant per antibody. A control carries the same label in both.
gene_results <- list()
for (version in names(paths)) {
  folder <- paths[[version]]
  profile <- readRDS(file.path(folder,"lab100_profiles.rds"))
  genes <- readRDS(file.path(folder,"lab100_genes_unrounded.rds"))
  genes25 <- readRDS(file.path(folder,"lab25_genes_unrounded.rds"))
  stopifnot(identical(genes$gid,genes25$gid))
  for (mark in marks) {
    key <- paste0("early_",mark)
    assay <- profile[[key]]
    ids <- tracks$track[which(tracks[[version]]==mark)]
    stopifnot(setequal(assay$labels,ids),length(unique(assay$design[,2]))==1L)
    keep <- which(assay$valid)
    # At a single collection the slope in 19e is the mean log2
    # difference. Preserve its Welch interval and enumerate all ways
    # to label this many of the observed libraries as mutants.
    fit <- as.data.frame(identity_contrast(t(assay$x[keep,,drop=FALSE]),assay$mutant))
    stopifnot(max(abs(fit$delta-assay$change[keep]))<1e-12)
    gene_results[[paste(version,mark)]] <- data.frame(version,mark,
       genes[keep,c("gid","name","panel")],main100=genes$main[keep],main25=genes25$main[keep],fit)
    cat(version,key,length(keep),"eligible genes and",unique(fit$n_perm),"label assignments\n")
  }
}
gene_effects <- bind_rows(gene_results)
write_precise(gene_effects,file.path(out,"gene_effects.tsv.gz"))

# 2. A gene contributes to the Brd4-minus-Etv1 score within each
# physical library using its weights in 19f. The permutation unit
# remains the library. Leave gene weights and observed profiles fixed.
panels <- groups <- interactions <- list()
for (version in names(paths)) {
  for (tag in c("lab100","lab25")) {
    read_model <- function(table) readRDS(file.path(paths[[version]],paste0(tag,"_",table,"_unrounded.rds")))
    libraries <- read_model("libraries")
    tests <- read_model("contrasts")
    changes <- read_model("groups")
    for (mark in marks) {
      key <- paste(version,tag,mark)
      scores <- subset(libraries,metric==mark & age=="early")
      tests_early <- subset(tests,metric==mark & age=="early")
      comparison <- subset(tests,metric==mark & age=="interaction")
      layout <- split(scores,scores$design)
      reference <- layout[[1L]]
      ids <- reference$sample
      genotype <- as.logical(reference$genotype)
      values <- vapply(tests_early$design,function(design) {
        x <- layout[[design]]
        stopifnot(identical(x$sample,ids),identical(as.logical(x$genotype),genotype))
        x$contrast
      },numeric(length(ids)))
      fit <- as.data.frame(identity_contrast(values,genotype))
      stopifnot(max(abs(tests_early$estimate-fit$delta))<1e-10,
                max(abs(tests_early$lo-fit$lo))<1e-10,max(abs(tests_early$hi-fit$hi))<1e-10)
      panels[[key]] <- data.frame(version,tag,tests_early,p=fit$p,n_perm=fit$n_perm,p_perm=fit$p_perm)
      groups[[key]] <- data.frame(version,tag,subset(changes,metric==mark & age=="early"))
      interactions[[key]] <- data.frame(version,tag,comparison)
    }
  }
}
panel_effects <- bind_rows(panels)
within_panel <- bind_rows(groups)
age_interactions <- bind_rows(interactions)
print(filter(panel_effects,tag=="lab100",design=="external") %>%
        select(version,metric,estimate,lo,hi,n_mut,n_perm,p_perm))
write_precise(panel_effects,file.path(out,"panel_effects.tsv.gz"))
write_precise(within_panel,file.path(out,"within_panel.tsv.gz"))
write_precise(age_interactions,file.path(out,"age_interactions.tsv.gz"))

# 3. A sign change can be small relative to uncertainty. Track both the
# direction and whether the interval includes zero. Keep every individual
# estimate in the preceding tables, including sensitivity designs.
compare_versions <- function(x,keys,label) {
  before <- filter(x,version=="recorded") %>% select(all_of(keys),estimate,lo,hi)
  after <- filter(x,version!="recorded") %>% select(version,all_of(keys),estimate,lo,hi)
  stopifnot(!anyDuplicated(before[keys]),!anyDuplicated(after[c("version",keys)]))
  pairs <- left_join(after,before,by=keys,suffix=c("","_recorded"))
  pairs %>% group_by(version,tag,metric) %>%
    summarise(comparison=label,n=n(),common=sum(is.finite(estimate_recorded)),
       sign_changes=sum(sign(estimate)!=sign(estimate_recorded),na.rm=TRUE),
       interval_changes=sum((lo>0 | hi<0)!=(lo_recorded>0 | hi_recorded<0),na.rm=TRUE),
       largest_shift=max(abs(estimate-estimate_recorded),na.rm=TRUE),.groups="drop")
}
gene_panels <- bind_rows(mutate(gene_effects,tag="all"),
                         filter(gene_effects,main100) %>% mutate(tag="lab100"),
                         filter(gene_effects,main25) %>% mutate(tag="lab25")) %>%
  rename(estimate=delta,metric=mark)
key <- c("tag","metric","design")
impact <- bind_rows(compare_versions(gene_panels,c("tag","metric","gid"),"gene"),
                    compare_versions(panel_effects,key,"panel_difference"),
                    compare_versions(within_panel,c("tag","metric","panel"),"within_panel"),
                    compare_versions(age_interactions,key,"adult_minus_early"))
print(filter(impact,tag=="lab100"))
write_precise(impact,file.path(out,"changes.tsv.gz"))
cat("Saved early antibody assignment sensitivities in",out,"\n")
