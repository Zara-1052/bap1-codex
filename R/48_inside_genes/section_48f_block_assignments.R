# 48_inside_genes/section_48f_block_assignments.R
# Which two parts of each expressed gene differ most in H3K36me2 response?
# Unit: one gene and one assignment of the six adult H3K36me2 pairs.
# Inputs: 48e block definitions and initial Polycomb pair and weight tables.
# Outputs: 48_inside_genes/blocks/{block_weights.rds,split_gap_checks.tsv.gz,
# assigned_blocks.tsv.gz,split_roles.tsv}
# Working directory: research/R
# Rscript 48_inside_genes/section_48f_block_assignments.R

suppressPackageStartupMessages(library(dplyr))
source("shared/decimal_input.R")
source("shared/geo_records.R")
source("shared/precision.R")
poly <- Sys.getenv("BAP1_BLOCK_SOURCE","../investigations/polycomb/results")
out <- Sys.getenv("BAP1_BLOCK_OUTPUT","48_inside_genes/blocks")
reference <- read.delim(file.path(out,"polycomb_reference.tsv"))
paths <- file.path(poly,reference$file)
stopifnot(all(vapply(paths,file_sha,"")==reference$sha256))
blocks <- readRDS(file.path(out,"block_definitions.rds"))$blocks
# Decode these two published decimal weight tables with the same
# reader used by the original downstream calculation.
pairs <- tsv_decimal(paths[3])
roster <- tsv_decimal(paths[4])
samples <- paste0("adult_k36me2_",rep(c("ctrl","mut"),each=6),"_main_",1:6)
stopifnot(all(pairs$mode=="map30" & pairs$area=="internal" & pairs$driver=="k36" &
              pairs$match=="sequence" & pairs$baseline=="none"))
print(table(pairs$split))
print(xtabs(~driver+match,filter(roster,mode=="map30",area=="internal")))

# 1. Within one gene, two pairs nominate a high and a low block.
# A separate pair of pairs supplies the control measurement for
# matching. The remaining two assess whether the difference recurs.
signal <- log2(1+as.matrix(blocks[samples]))
response <- signal[,7:12]-signal[,1:6]
colnames(response) <- paste0("pair",1:6)
example <- pairs[pairs$id==blocks$id[1] & pairs$split==0, ]
print(example)
example_blocks <- match(c(example$high,example$low),blocks$block)
print(data.frame(blocks[example_blocks,c("name","chrom","start","end","ordinal")],
                 response[example_blocks, ,drop=FALSE]))

# 2. Reconstruct the signed difference of the two nominated blocks.
# Pair 4 has an uncertain mutant label. Keep its exact role in each
# split so the contrasts can later exclude use of that mutant.
read_pairs <- function(x) {
  stopifnot(length(unique(x))==1L)
  as.integer(strsplit(x[1],",",fixed=TRUE)[[1]])
}
empty_weights <- function() matrix(0,nrow(blocks),2,dimnames=list(NULL,c("high","low")))
split_list <- split(pairs,pairs$split)
roles <- checks <- assigned <- list()
for (k in names(split_list)) {
  p <- split_list[[k]]
  high <- match(p$high,blocks$block)
  low <- match(p$low,blocks$block)
  stopifnot(!anyNA(c(high,low)),all(p$id==blocks$id[high] & p$id==blocks$id[low]),!anyDuplicated(p$id),
            all(blocks$internal[c(high,low)]),all(blocks$expressed[c(high,low)]),all(high!=low))
  select_pair <- read_pairs(p$selected)
  balance_pair <- read_pairs(p$control)
  validate_pair <- read_pairs(p$checked)
  ids <- rbind(select_pair,balance_pair,validate_pair)
  stopifnot(identical(sort(as.vector(ids)),1:6),all(ids[,1]<=3),all(ids[,2]>=4))
  gap <- response[high, ]-response[low, ]
  nomination <- rowMeans(gap[,select_pair])
  validation <- rowMeans(gap[,validate_pair])
  checks[[k]] <- data.frame(split=p$split,id=p$id,high=p$high,low=p$low,weight=p$weight,
              nomination,validation,selected_gap=p$selected_gap,held_gap=p$held_gap)
  if (max(abs(nomination-p$selected_gap),abs(validation-p$held_gap))>2e-7)
    stop("Check the H3K36me2 panel for split ",k)
  w <- empty_weights()
  w[high,"high"] <- p$weight
  w[low,"low"] <- p$weight
  stopifnot(max(abs(colSums(w)-1))<1e-8)
  assigned[[k]] <- w
  roles[[k]] <- data.frame(p[1,c("split","selected","control","checked")],
           assigned=4L %in% select_pair,validation=4L %in% validate_pair,control_only=4L %in% balance_pair)
}
roles <- bind_rows(roles)
print(colSums(roles[c("assigned","control_only","validation")]))
write_precise(roles,file.path(out,"split_roles.tsv"))
write_precise(bind_rows(checks),file.path(out,"split_gap_checks.tsv.gz"))

# 3. The published averages include other nomination and balancing
# schemes. Preserve each baseline until both block arms have unit mass.
# The same gene must contribute equal mass to both arms after averaging.
internal <- filter(roster,mode=="map30",area=="internal")
groups <- distinct(internal,driver,match) %>% arrange(driver,match)
weights <- list()
for (i in seq_len(nrow(groups))) {
  driver_id <- groups$driver[i]
  model <- groups$match[i]
  group <- filter(internal,driver==driver_id,match==model)
  by_baseline <- lapply(split(group,group$baseline),function(x) {
    j <- match(x$block,blocks$block)
    stopifnot(!anyNA(j),!anyDuplicated(j),all(blocks$internal[j] & blocks$expressed[j]),
              all(x$id==blocks$id[j]))
    w <- empty_weights()
    w[j, ] <- as.matrix(x[c("high","low")])
    stopifnot(max(abs(colSums(w)-1))<1e-8)
    w
  })
  stopifnot(length(by_baseline)==if (model %in% c("raw","sequence")) 1L else 2L)
  average <- Reduce("+",by_baseline)/length(by_baseline)
  mass <- rowsum(average,blocks$id)
  stopifnot(max(abs(mass[,1]-mass[,2]))<1e-10)
  weights[[paste(driver_id,model)]] <- average
}
primary <- weights[["k36 sequence"]]
from_pairs <- Reduce("+",assigned)/length(assigned)
stopifnot(max(abs(primary-from_pairs))<1e-12)
trace <- data.frame(blocks[c("block","id","name","chrom","start","end","internal","expressed")],
   primary,from_high=from_pairs[,1],from_low=from_pairs[,2])
print(head(filter(trace,name=="Xkr4",high+low>0)))
write_precise(trace,file.path(out,"assigned_blocks.tsv.gz"))
saveRDS(list(block=blocks$block,weights=weights,assigned=assigned,roles=roles,groups=groups),
        file.path(out,"block_weights.rds"))
cat(length(assigned),"assignments and",length(weights),"models saved in",out,"\n")
