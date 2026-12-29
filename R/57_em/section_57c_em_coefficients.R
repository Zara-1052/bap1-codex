# 57_em/section_57c_em_coefficients.R
# Does the adult relationship between strand preference and EM-seq signal change?
# Unit: a CpG with both strands observed in the specified sample or samples.
# Inputs: 57a reconstructed paired release, 56a screen memberships, 53d scores.
# Outputs: 57_em/tables/{support.tsv.gz,pools.tsv.gz,strand_fits.rds,design.rds}
# Working directory: research/R
# Rscript 57_em/section_57c_em_coefficients.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/strand_model.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data <- em_panel()
panel <- data$panel
chrom <- match(panel$chrom,autosomes)
design <- strand_design(panel)
coverage_rules <- c("each1","each3","all1","all3","all5","each1_reported")
stopifnot(identical(data$samples,c(paste0("ctrl_",pair_labels),paste0("mut_",pair_labels))),
          max(data$depth)<10000L,!anyNA(chrom))

# 1. Start with a male adult control from batch 1. Its selection
# uses batch 2 controls, here with P12 suffix 1. At least one call
# per strand in this library suffices for the prespecified analysis.
first <- "ctrl_M1"
groups <- screen_sites(panel,"12")
use <- em_selection(data,first,groups$gain,"each1")
measure <- em_responses(data,first,use)
print(head(data.frame(panel[use,1:3],design[use, ],measure)))
example <- strand_fit(design[use, ],measure,chrom[use],check=TRUE)
print(example["full", , ])
cat(length(use),"measured sites among",sum(groups$gain),"selected normal gains\n")

# 2. For each physical pair use the opposite adult batch for screening.
# Compare the recovered integer fractions with the supplied percentages
# and vary whether the coverage cutoff applies to one or all eight pools.
fit_pair <- function(pair) {
  ids <- paste0(c("ctrl_","mut_"),pair)
  screens <- paste0(1:2,3L-as.integer(substr(pair,2,2)))
  records <- support <- estimates <- list()
  for (screen in screens) {
    sets <- screen_sites(panel,screen)
    for (group in strand_groups) {
      rules <- if (group %in% c("gain","loss","stable")) coverage_rules else c("each1","each3","all3")
      for (rule in rules) {
        fits <- list()
        for (id in ids) {
          pick <- em_selection(data,id,sets[[group]],rule)
          y <- em_responses(data,id,pick,rule=="each1_reported")
          label <- paste(pair,screen,group,rule,id)
          b <- strand_fit(design[pick, ],y,chrom[pick],rule=="each1" && group %in% c("gain","stable"))
          fits[[id]] <- b
          windows <- chrom[pick]*1e9+panel$start[pick]
          info <- data.frame(group,screen=as.integer(screen),sample=id,pair,coverage=rule,
            eligible=sum(sets[[group]]),measured=length(pick),windows=length(unique(windows)),
            plus_depth=mean(data$depth[pick,id,1]),minus_depth=mean(data$depth[pick,id,2]))
          support[[label]] <- info
          estimates[[label]] <- data.frame(info,response=colnames(y),t(b[1, , ]),row.names=NULL)
        }
        contrast <- list(ctrl=fits[[1]],mut=fits[[2]],mut_minus_ctrl=fits[[2]]-fits[[1]])
        records[[paste(group,rule,substr(screen,1,1))]] <- contrast
      }
    }
  }
  cat(pair,length(records),"screen comparisons\n")
  list(fits=records,support=bind_rows(support),pools=bind_rows(estimates))
}
by_pair <- parallel::mclapply(pair_labels,fit_pair,mc.cores=min(4L,workers),mc.preschedule=FALSE)
bad <- which(!vapply(by_pair,is.list,TRUE))
if (length(bad)) stop(by_pair[[bad[1L]]])

# 3. Keep the two selections visible. These two estimates share an
# adult library and become one pool measurement in the next section.
support <- bind_rows(lapply(by_pair,"[[","support"))
pools <- bind_rows(lapply(by_pair,"[[","pools"))
fits <- setNames(lapply(by_pair,"[[","fits"),pair_labels)
print(pools %>% filter(group=="gain",response=="strand_T",coverage=="each1") %>%
        select(sample,screen,eligible,measured,A,TM,shift_A))
write_precise(support,file.path(em_tables,"support.tsv.gz"))
write_precise(pools,file.path(em_tables,"pools.tsv.gz"))
saveRDS(fits,file.path(em_tables,"strand_fits.rds"))
saveRDS(design,file.path(em_tables,"design.rds"))
cat(nrow(support),"library fits and",nrow(pools),"responses saved in",em_tables,"\n")
