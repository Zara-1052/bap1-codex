# 85_window_prediction/section_85b_chromatin_history.R
# Which chromatin features distinguish sites with a normal gain in both groups?
# Unit: one 500 bp window with chromatin measured over 1 kb or two outer flanks.
# Inputs: 85a DNA, 80d individual band measurements, 81e included samples,
#         and 81d prior positive weights.
# Outputs: 85_window_prediction/tables/{context_input.rds,context_frozen.tsv,
#          group_profiles.tsv,mark_sources.tsv}
# Working directory: research/R
# Rscript 85_window_prediction/section_85b_chromatin_history.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/window_inputs.R")
sites <- readRDS(file.path(window_tables,"context_dna.rds"))
meta <- context_marks()
weights <- assigned_weights()
masks <- panel_masks()
data.table::setDTthreads(1L)
arms <- sort(unique(meta$arm),method="radix")

# 1. Include the recorded track means for H2A.Z and H3K36me2.
# Other signals use uniquely positioned fragments per million readable
# fragments per kb. The two outer arms have a total length of 19 kb.
print(count(meta,arm,kind,gt))
write_precise(meta[c("arm","name","gt","kind","collection","lib")],file.path(window_tables,"mark_sources.tsv"))
example <- context_signal(sites,filter(meta,arm=="adult_k36me2"))
print(head(as.data.frame(example)))
signals <- list()
for (label in arms) {
  members <- meta[meta$arm==label, ]
  signals <- c(signals,context_signal(sites,members))
}
input <- bind_cols(sites,as.data.frame(signals))
saveRDS(input,file.path(window_tables,"context_input.rds"))

# 2. Use the original and raw-U matches separately. Their common
# window mask is stricter than 85a. This is a descriptive check,
# independent of the group-free prediction model below.
w <- weights %>% filter(comparison %in% c("original","raw_U")) %>%
  inner_join(filter(masks,windows) %>% select(row),by="row",relationship="many-to-one")
w$i <- match(w$row,input$row)
bad <- which(is.na(w$i) | w$group!=input$arm[w$i] | (w$comparison=="raw_U" & !input$Ub_hi[w$i]))
if (length(bad)) { print(w[bad[1], ]); stop("Mismatched matched-window assignment") }
print(head(w))
fields <- c("oe","nref","gc","Ub_size","distal","island","prom","P7","P60","d4","d8","d14",
            "k4_12_ref","ac12_d","k27_12_d","ub12_d",names(signals))

# 3. For every feature renormalize within the measured subset.
# Give each of the eight assignments equal weight in the final mean.
summarize_assignment <- function(part) {
  d <- input[part$i,fields]
  bind_rows(lapply(fields,function(name) {
    y <- as.numeric(d[[name]])
    ok <- is.finite(y)
    mass <- sum(part$weight[ok])
    value <- if (any(ok)) sum(y[ok]*part$weight[ok])/mass else NA_real_
    data.frame(part[1,c("comparison","assignment","group")],field=name,n=nrow(part),
               covered=sum(ok),mass,value,row.names=NULL)
  }))
}
records <- bind_rows(lapply(split(w,list(w$comparison,w$assignment,w$group),drop=TRUE),summarize_assignment))
summary <- records %>% group_by(comparison,field,group) %>%
     summarise(observed=sum(is.finite(value)),mean=mean(value,na.rm=TRUE),.groups="drop")
print(summary %>% filter(comparison=="raw_U",field %in% c("oe","Ub_size","center1k_adult_ub_D",
           "center1k_adult_k27_D","center1k_adult_k36me2_C","center1k_adult_atac_D","center1k_P12_k27_D")))
write_precise(records,file.path(window_tables,"context_frozen.tsv"))
write_precise(summary,file.path(window_tables,"group_profiles.tsv"))
cat(nrow(input),"windows with",ncol(input),"columns and",nrow(records),"descriptive means in",window_tables,"\n")
