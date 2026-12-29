# 68_response/section_68nb04_exact_word_projection.R
# Is the association present after removing both tile and complete 8-mer effects?
# Unit: a residual cross-product matrix for each age screen and mark-defined group.
# Inputs: 68ns02 primary dyads and 53d biochemical scores.
# Outputs: tables/exact_words_{index.tsv,moments.rds} and word_references.tsv.gz.
# Working directory: research/R
# Rscript 68_response/section_68nb04_exact_word_projection.R

source("68_response/local_response.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
d <- tail_sites()
profile <- read_preferences()
panels <- expand.grid(group=response_sets,split=age_screens,stringsAsFactors=FALSE)
remaining <- setdiff(response_terms,sequence_terms)

# 1. The fixed effects are shared across chromosomes. Removing
# sequence effects separately in each chromosome would condition on
# a different set of contrasts. Use the entire selected population.
estimate_panel <- function(j) {
  group <- panels$group[j]
  key <- panels$split[j]
  i <- which(d$masks[,paste(group,key,sep="_")])
  external <- external_scores(d,i,profile)
  y <- site_table(d,i,key,external)[,remaining]
  projection <- word_products(y,d$region[i],d$words[i])
  cat(key,group,length(i),"dyads,",projection$index$df_word,"word effects, error",
      projection$index$orthogonality,"\n")
  list(index=data.frame(split=key,group,projection$index),matrix=projection$matrix,
       choices=data.frame(split=key,group,projection$choices))
}
parts <- parallel::mclapply(seq_len(nrow(panels)),estimate_panel,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(panels$group[bad[1]]," ",parts[[bad[1]]])

# 2. Persist the reference word in each connected component. The
# effects in this branch have split ranges but no genomic interval
# because this projection was not repeated after omitting chromosomes.
index <- dplyr::bind_rows(lapply(parts,"[[","index"))
choices <- dplyr::bind_rows(lapply(parts,"[[","choices"))
matrices <- lapply(parts,"[[","matrix")
print(index[1:8,])
write_precise(index,file.path(response_tables,"exact_words_index.tsv"))
write_precise(choices,file.path(response_tables,"word_references.tsv.gz"))
saveRDS(list(index=index,matrices=matrices),file.path(response_tables,"exact_words_moments.rds"))
cat("Saved",nrow(index),"complete-word adjustment matrices in",response_tables,"\n")
