# 48_inside_genes/section_48h_pool_roles.R
# Does the within-gene comparison depend on which libraries chose the blocks?
# Unit: one assignment of the six H3K36me2 pairs, then a subset of assignments.
# Inputs: 48e lab observations, 48f individual and average block weights.
# Outputs: 48_inside_genes/blocks/{all_assignments,index_21}.tsv
# Working directory: research/R
# Rscript 48_inside_genes/section_48h_pool_roles.R

suppressPackageStartupMessages(library(dplyr))
source("48_inside_genes/block_contrasts.R")
out <- Sys.getenv("BAP1_BLOCK_OUTPUT","48_inside_genes/blocks")
x <- readRDS(file.path(out,"dna.rds"))
scores <- readRDS(file.path(out,"block_weights.rds"))
roles <- scores$roles
weights <- scores$assigned
primary <- scores$weights[["k36 sequence"]]
stopifnot(identical(x$block,scores$block),identical(as.character(roles$split),names(weights)))

# 1. Keep the primary gene exclusions fixed. Otherwise changing
# the assignment could also change which genes we compare.
status <- block_eligibility(x,x,primary,"clean")
keep <- status$keep
responses <- block_responses(block_chemistry(x[keep, ]))$means
comparison <- function(w) {
  scaled <- normalize_blocks(w,keep)
  delta <- crossprod(scaled[,1]-scaled[,2],responses)
  as.data.frame(delta)
}
print(roles[1, ])
print(comparison(weights[[1]])[c("adult_T","adult_M","adult_H","adult_share")])
rows <- bind_rows(lapply(seq_along(weights),function(i) {
  w <- weights[[i]]
  data.frame(roles[i, ],mass=sum(w[keep,1]),comparison(w))
}))
print(rows %>% group_by(assigned,validation,control_only) %>%
   summarise(splits=n(),min_total=min(adult_T),max_total=max(adult_T),
             min_share=min(adult_share),max_share=max(adult_share),.groups="drop"))
write_precise(rows,file.path(out,"all_assignments.tsv"))

# 2. Compare the uncertain pair's involvement in nomination to a
# requirement that only its control contributes. Average block weights
# first and renormalize the retained mass after restricting assignments.
average_weights <- function(selected) Reduce("+",weights[selected])/sum(selected)
panels <- list(all=primary,pair4_has_no_mutant_role=average_weights(roles$control_only),
               pair4_nomination=average_weights(roles$assigned))
sensitivity <- bind_rows(lapply(names(panels),function(name)
    data.frame(panel=name,comparison(panels[[name]]))))
print(sensitivity[c("panel","adult_T","adult_M","adult_H","adult_share")])
write_precise(sensitivity,file.path(out,"index_21.tsv"))
cat("Saved",nrow(rows),"overlapping assignments and",nrow(sensitivity),"summaries in",out,"\n")
