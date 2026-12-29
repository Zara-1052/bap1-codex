# 53_sequence/section_53u_boundaries.R
# Do the ten changed P20 memberships affect adjusted or decomposed results?
# Unit: a supported original estimate and the otherwise identical full-end estimate.
# Inputs: 53j2, 53o, 53q and 53s full and conservative gene-end branches.
# Outputs: 53_sequence/tables/{cross,composition}_boundary.tsv.gz and boundary_impact.tsv
# Working directory: research/R
# Rscript 53_sequence/section_53u_boundaries.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "53_sequence/tables"
data.table::setDTthreads(1L)
load_table <- function(file) data.table::fread(file.path(tables,file),na.strings="NA",data.table=FALSE)
measure <- function(x) {
  x %>% group_by(comparison) %>%
    summarise(estimates=n(),signs=sum(sign_change),interval_switches=sum(interval_change),
              largest_absolute=max(abs(delta)),.groups="drop")
}
compare_ends <- function(original,alternate,by,comparison) {
  fields <- c(by,"value","lo","hi")
  old <- select(original,all_of(fields))
  new <- select(alternate,all_of(fields))
  result <- inner_join(old,new,by=by,relationship="one-to-one",suffix=c("_old","_new"))
  stopifnot(nrow(result)==nrow(new),nrow(result)==nrow(old))
  result %>% mutate(comparison=comparison,delta=value_new-value_old,
     sign_change=sign(value_new)!=sign(value_old),
     interval_change=(lo_new>0)!=(lo_old>0) | (hi_new<0)!=(hi_old<0))
}

# 1. Check the estimability of each crossed model as well as its
# estimated sequence effects. A change in support can affect definiteness.
crossed <- diagnostics <- list()
for (depth in c(3,8)) {
  read_cross <- function(type,variant) {
    ext <- if (type %in% c("effects","differences")) ".tsv.gz" else ".tsv"
    d <- load_table(paste0("cross_",type,"_",depth,variant,ext))
    d[d$group %in% c("P20_high","P20_low"), ]
  }
  for (type in c("effects","differences","fit","prediction")) {
    original <- read_cross(type,"")
    alternate <- read_cross(type,"_full_end")
    keys <- intersect(c("depth","group","reference","adjustment","feature","outcome"),names(original))
    tag <- paste(type,depth)
    if (type %in% c("fit","prediction")) {
      if (type=="fit") {
        original$purpose <- startsWith(original$error,"prediction")
        alternate$purpose <- startsWith(alternate$error,"prediction")
        keys <- c(keys,"purpose")
      }
      diagnostics[[tag]] <- full_join(original,alternate,by=keys,relationship="one-to-one",
           suffix=c("_old","_new")) %>% mutate(comparison=tag)
    } else crossed[[tag]] <- compare_ends(original,alternate,keys,tag)
  }
}
cross <- bind_rows(crossed)
status <- bind_rows(diagnostics)
print(count(filter(status,startsWith(comparison,"fit")),comparison,error_old,error_new))
write_precise(cross,file.path(tables,"cross_boundary.tsv.gz"))
write_precise(status,file.path(tables,"cross_boundary_diagnostics.tsv.gz"))

# 2. The P20-high subset also occurs in the amount and share analysis.
# Include the direct loss-minus-stable contrast on the same windows.
components <- list()
for (dataset in c("lab","He")) for (type in c("decomposed","decomposition_contrasts")) {
  name <- paste0(type,"_",dataset)
  original <- load_table(paste0(name,".tsv.gz"))
  second <- load_table(paste0(name,"_full_end.tsv.gz"))
  second$group <- sub("_restored$","",second$group)
  if ("other" %in% names(second)) second$other <- sub("_restored$","",second$other)
  keys <- intersect(c("series","group","other","effect","model","feature","component"),names(second))
  first <- filter(original,group %in% unique(second$group))
  if ("other" %in% names(first)) first <- filter(first,other %in% unique(second$other))
  components[[name]] <- compare_ends(first,second,keys,name)
}
both <- bind_rows(components)
write_precise(both,file.path(tables,"composition_boundary.tsv.gz"))
standard <- load_table("gene_end_estimates.tsv.gz") %>% mutate(delta=change,comparison=paste0("slope ",stage))
pairs <- load_table("pairs_gene_end_changes.tsv.gz") %>% mutate(comparison=paste0("pairs ",method))
report <- bind_rows(measure(standard),measure(pairs),measure(cross),measure(both))
print(report)
write_precise(report,file.path(tables,"boundary_impact.tsv"))
cat("Saved gene-end effects and interval checks in",tables,"\n")
