# 15_cell_identity/historical/section_15p2_bulk_response.R
# Historical comparison. Does the treatment of unassigned Sepp nuclei change a bulk response?
# Unit    One score per Bap1 library and panel, then one mutant-minus-control coefficient
# Inputs  15p earlier and revised ranks, unaffected 15e marker sets, 10a and 10d counts
# Outputs 15_cell_identity/historical/{panel_members,animal_scores,panel_fits,
#         panel_impact,significance_changes,subtype_changes}.tsv or .tsv.gz
# From research/R in cleave run   Rscript 15_cell_identity/historical/section_15p2_bulk_response.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/atlas_models.R")
source("shared/precision.R")
tables <- "15_cell_identity/tables"
out <- "15_cell_identity/historical"
rna <- "10_rna/tables"
ranks <- read.delim(file.path(out,"sepp_rank_switches.tsv"))
available <- read.delim(file.path(tables,"membership_resolved.tsv.gz"),na.strings="")
context <- read.delim(file.path(tables,"gene_context.tsv.gz"),na.strings="")
metadata <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
metadata$stratum <- adult_sample_strata(metadata)
versions <- c("earlier","corrected")
ages <- c("p12","adult")
stopifnot(!anyDuplicated(context$gene),!anyDuplicated(metadata$accession))

# 15p2.1  Recreate the same complete testing family under each denominator
# Only the Sepp panels use the changed reference. Keep the same adult
# reference genes, individuals, regional contrasts and test definitions.
unchanged <- available %>% filter(!startsWith(panel,"Sepp_")) %>%
  select(panel,gene,rank,frac)
membership <- bind_rows(lapply(versions,function(version) {
  d <- ranks[ranks[[version]],]
  selected <- data.frame(panel=d$panel,gene=d$gene,rank=d[[paste0("rank_",version)]],
                         frac=d[[paste0("share_",version)]])
  stopifnot(all(table(selected$panel)==20L))
  bind_rows(unchanged,selected) %>% mutate(version=version)
}))
membership$gene_id <- context$gene_id[match(membership$gene,context$gene)]
stopifnot(!anyNA(membership),!anyDuplicated(membership[c("version","panel","gene_id")]))
print(filter(membership,panel=="Sepp_later_UBC_Trpc3",rank>=18) %>% arrange(version,rank))
write_precise(membership,file.path(out,"panel_members.tsv.gz"))
pairs <- list(Eomes_vs_UBC=c("Eomes","UBC_20"),UBC_vs_GC=c("UBC_20","Granule_20"),
              Eomes_vs_GC=c("Eomes","Granule_20"))
for (cell in c("Granule","Purkinje","MLI1","Bergmann")) {
  pairs[[paste0(cell,"_regional")]] <- paste0(cell,c("_IX_X","_other"))
}
for (period in c("postnatal","later")) {
  pairs[[paste0("Sepp_",period,"_subtype")]] <- paste0("Sepp_",period,c("_UBC_Hcrtr2","_UBC_Trpc3"))
}

# 15p2.2  Keep the Bap1 observations independent of the external ranking
# One library supplies one equally weighted mean log2(count + 1). Derive
# the Hcrtr2-type minus Trpc3-type difference within the same library.
scores <- list()
for (stage in ages) {
  f <- file.path(rna,paste0("salmon_",stage,"_adjusted_normalized_counts.tsv"))
  counts <- as.matrix(read.delim(f,row.names=1))
  id <- colnames(counts)
  samples <- metadata[match(id,metadata$accession),]
  stopifnot(all(samples$stage==stage))
  for (version in versions) {
    d <- membership[membership$version==version,]
    values <- lapply(split(d,d$panel),function(x) {
      genes <- x$gene_id[order(x$rank)]
      colMeans(log2(1+counts[genes,,drop=FALSE]))
    })
    for (gene in c("Eomes","Hcrtr2","Dnmt1")) {
      values[[gene]] <- log2(1+counts[context$gene_id[context$gene==gene],])
    }
    for (name in names(pairs)) {
      pair <- pairs[[name]]
      values[[name]] <- values[[pair[1]]]-values[[pair[2]]]
    }
    stopifnot(all(vapply(values,length,0L)==length(id)))
    record <- bind_rows(lapply(names(values),function(name) {
      data.frame(version,stage,panel=name,index=id,score=as.numeric(values[[name]]))
    }))
    scores[[paste(stage,version)]] <- record
  }
}
animals <- bind_rows(scores)
stopifnot(!anyDuplicated(animals[c("version","panel","index")]),all(is.finite(animals$score)))
print(filter(animals,panel=="Sepp_later_subtype",stage=="adult") %>% head())
write_precise(animals,file.path(out,"animal_scores.tsv.gz"))

# 15p2.3  Refit all panels and recalculate BH within each family
# An unchanged coefficient can acquire a new adjusted P value when
# other panels in its family change. Fit with and without metadata.
compare_panel <- function(d) {
  m <- metadata[match(d$index,metadata$accession),]
  raw <- score_model(d$score,m,FALSE)
  adjusted <- score_model(d$score,m,TRUE)
  data.frame(adjust=c(TRUE,FALSE),rbind(adjusted,raw))
}
fits <- animals %>% group_by(version,stage,panel) %>% group_modify(~compare_panel(.x)) %>%
  group_by(version,stage,adjust) %>%
  mutate(tests=n(),q=p.adjust(p,"BH"),called=q<.05) %>% ungroup()
write_precise(fits,file.path(out,"panel_fits.tsv"))
early <- filter(fits,version=="earlier") %>% select(-version)
fixed <- filter(fits,version=="corrected") %>% select(-version)
impact <- full_join(early,fixed,by=c("stage","panel","adjust"),
                    suffix=c("_earlier","_corrected"),relationship="one-to-one") %>%
  mutate(delta_change=delta_corrected-delta_earlier,q_change=q_corrected-q_earlier,
         call_changed=called_earlier!=called_corrected,
         sign_changed=sign(delta_earlier)!=sign(delta_corrected))
stopifnot(!anyNA(impact),all(impact$tests_earlier==impact$tests_corrected))
subtypes <- filter(impact,grepl("_subtype$",panel)) %>%
  select(stage,panel,adjust,delta_earlier,lo_earlier,hi_earlier,q_earlier,
         delta_corrected,lo_corrected,hi_corrected,q_corrected,call_changed)
changed <- filter(impact,call_changed)
print(as.data.frame(filter(subtypes,adjust)))
print(as.data.frame(select(changed,stage,panel,adjust,delta_earlier,delta_corrected,q_earlier,q_corrected)))
cat(sum(impact$sign_changed),"coefficient sign changes and",sum(impact$call_changed),"BH crossings\n")
write_precise(impact,file.path(out,"panel_impact.tsv"))
write_precise(changed,file.path(out,"significance_changes.tsv"))
write_precise(subtypes,file.path(out,"subtype_changes.tsv"))
cat("Saved the full fit, denominator comparison and focused corrections in",out,"\n")
