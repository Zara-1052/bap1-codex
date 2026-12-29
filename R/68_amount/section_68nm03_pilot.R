# 68_amount/section_68nm03_pilot.R
# What observation on chromosomes 1–4 motivated a reserved test?
# Unit: one pilot coefficient by sample, screen, outcome and score.
# Inputs: 68nm02 core chromosome products for the first four autosomes.
# Outputs: tables/pilot.tsv.gz, tables/pilot_summary.tsv and historical/pilot_early.tsv.gz.
# Working directory: research/R
# Rscript 68_amount/section_68nm03_pilot.R

suppressPackageStartupMessages(library(dplyr))
source("68_amount/estimate_slopes.R")
pilot_chromosomes <- paste0("chr",1:4)
terms <- c("common TM","common A","formation E1","level mean","marginal TM")
history <- "68_amount/historical"
dir.create(history,showWarnings=FALSE)
dir.create(amount_tables,showWarnings=FALSE)
data.table::setDTthreads(1L)

# 1. Refit each sample and each screening split. No reserved
# chromosome enters the weights, estimates or printed means.
input <- stack_chromosomes("core",pilot_chromosomes)
metadata <- input$meta
stopifnot(all(lengths(input$sets)==4))
pilot <- bind_rows(lapply(seq_len(nrow(metadata)),function(i) {
  totals <- Reduce(sum_products,input$sets[[i]])
  fit <- estimate_slopes(totals,metadata$kind[i],metadata$version[i])
  data.frame(metadata[rep(i,length(terms)),fit_fields],model=sub(" .*","",terms),
        pred=sub(".* ","",terms),fit$estimate[terms,],row.names=NULL)
}))
pilot$share[pilot$version!="positive"] <- NA_real_

# 2. The earliest diagnostic left placeholders for channels absent
# from the assay. Retain that version, then distinguish an unavailable
# measurement from a failure rate measured to be zero.
write_precise(pilot,file.path(history,"pilot_early.tsv.gz"))
absent <- c("failed","no_call","different","deleted","min_H","max_H")
lab <- pilot$sample %in% lab_ids
cat("Zero placeholders removed from",sum(lab)*length(absent),"lab cells and",sum(!lab),
    "nanopore untyped cells\n")
pilot[lab,absent] <- NA_real_
pilot$untyped[!lab] <- NA_real_
write_precise(pilot,file.path(amount_tables,"pilot.tsv.gz"))

# 3. Compare the directional slopes before inspecting chromosomes
# 5–19. The historical log rounded split means to three places.
focus <- c("T","M","H","amount","composition","share_weighted","share","failed","valid")
summary <- pilot %>% filter(sample %in% c(mouse_ids,"adult_control"),group %in% key_groups,
        model=="common",pred=="TM" | (pred=="A" & version=="primary")) %>%
  group_by(version,kind,sample,group,pred) %>% summarise(across(all_of(focus),mean),.groups="drop")
print(filter(summary,version=="primary",kind=="strand",group %in% c("gain","loss")))
write_precise(summary,file.path(amount_tables,"pilot_summary.tsv"))
cat("Saved",nrow(pilot),"pilot coefficients to",amount_tables,"\n")
