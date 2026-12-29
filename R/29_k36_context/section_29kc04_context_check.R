# 29_k36_context/section_29kc04_context_check.R
# How many active sites lie above both P21 medians, and how many support a comparison?
# Unit    one gain site and its total mass in each K36 arm
# Inputs  29kc01 P21 measurements, 29kc03 weights and 29l0 site roster
# Outputs 29_k36_context/tables/ k36_overlap_context.tsv, independent cell counts and effective sizes
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc04_context_check.R

library(data.table)
setDTthreads(1L)
source("29_k36_context/context_design.R")
out <- context_root
sites <- readRDS("29_polycomb/tables/rebalance/d.rds")
p <- readRDS(file.path(out,"active_reference.rds"))
weights <- fread(file.path(out,"k36_overlap_weights.tsv.gz"),dec=".")
matched <- weights[definition=="adj_joint" & method=="matched"]
stopifnot(identical(sites$landmark,p$landmark),identical(sites$landmark,matched$landmark))

# 29kc04.1  Return to IP and input before assigning either flag ----
# A negative adjusted value can exceed the cohort median.
# Confirm the adjustment directly. Assign ties to the lower side.
marks <- c("P21_H3K27me3","P21_H3K36me2")
measurements <- function(suffix) as.matrix(p[,paste0(marks,"_",suffix),with=FALSE])
adjusted <- measurements("adj")
direct <- log2((measurements("IP")+.25)/(measurements("input")+.25))
stopifnot(max(abs(direct-adjusted))<1e-10)
print(apply(adjusted,2L,median))
above <- sweep(adjusted,2L,apply(adjusted,2L,median),">")
cells <- data.table(above27=above[,1L],above36=above[,2L])[,.(n=.N),by=.(above27,above36)]
print(cells)
selected <- above[,1L] & above[,2L]
context <- cbind(landmark=sites$landmark,as.data.table(adjusted),above_both=selected)
print(table(selected))

# 29kc04.2  Verify structural zeros before measuring effective size ----
# Some sites enter opposite K36 tails on different splits.
# A site can never cross the fixed P21 classification.
w <- as.matrix(matched[,..context_arms])
stopifnot(all(w[selected,1:2]==0),all(w[!selected,3:4]==0),max(abs(colSums(w)-1))<1e-9)
sizes <- data.table(group=context_arms,support=colSums(w>0),effective=1/colSums(w^2))
print(sizes)
write_precise(context,file.path(out,"k36_overlap_context.tsv"))
write_precise(cells,file.path(out,"p21_cells.tsv"))
write_precise(sizes,file.path(out,"p21_support.tsv"))
cat("Saved the independent P21 check in",out,"\n")
