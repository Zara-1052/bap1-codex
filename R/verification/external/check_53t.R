# Rscript verification/external/check_53t.R
# Ten significant digits for the archive's decomposition, eleven for
# the pool dots. Require exact group definitions and bin midpoints.
source("verification/core/compare.R")
root <- "53_sequence/tables"
archive <- "../investigations/sequence/results"
plot <- readRDS(file.path(root,"plot_composition.rds"))
fields <- c("series","group","feature","model","effect","component")
num <- c("value","lo","hi","split_low","split_high")
pools <- c("F1","F2","M1","M2")
read_measure <- function(root) read_tsv(file.path(root,"figure_composition.tsv"))
read_pool <- function(root) read_tsv(file.path(root,"figure_control_pools.tsv"))
x <- read_measure(root)
y <- read_measure(archive)
dots <- read_pool(archive)
ev <- list(all=compare_tables(x,y,"composition",fields,num,1e-8,5.1e-10),
            lab=compare_tables(read_pool(root),dots,"pools","group",
                       c(num,pools,"pool_lo","pool_hi"),1e-8,5.1e-11))
for (part in c("bars","curves","centers")) {
  z <- plot[[part]]
  selected <- switch(part,
    bars=subset(y,group %in% c("gain","loss","stable") & effect=="adult_ctrl" &
                component %in% c("H","amount","remainder")),
    curves=subset(y,effect %in% c("adult_ctrl","adult") & !is.na(midpoint) & component=="H"),
    centers=subset(y,group %in% c("gain","loss","stable") & effect %in% c("He7","He79","adult_ctrl") & component=="H"))
  ev[[part]] <- compare_tables(z[names(y)],selected,part,fields,num,1e-8,5.1e-10)
}
obs <- plot$points
expected <- vapply(seq_len(nrow(obs)),function(i) {
  group <- as.character(obs$group[i])
  if (obs$age[i]==1) return(dots[[obs$observation[i]]][dots$group==group])
  stage <- c("He7","He79")[obs$age[i]-1]
  component <- if (obs$observation[i]=="mouse 1") "sample1_H" else "sample2_H"
  y$value[y$group==group & y$effect==stage & y$component==component]
},0)
ev$symbol <- compare_tables(data.frame(value=obs$measured),data.frame(value=expected),"individuals",
                            NULL,"value",1e-8,5.1e-10)
stopifnot(all(abs(obs$measured-expected)<1e-8),nrow(obs)==24,all(plot$curves$midpoint==plot$curves$band+5))
save_comparison(do.call(rbind,ev),"verification/external/53t.tsv")
