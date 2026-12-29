# Rscript verification/external/check_54opq.R
# Exact labels, keys, membership, denominators and eligibility. The released
# intermediates have ten significant digits. Allow the corresponding 5.1e-10
# relative, 5.1e-9 for nine-digit effects, and 1e-8 points for differences
# of two means after release rounding. Recheck unrounded chapter links too.
source("verification/core/compare.R")
source("shared/precision.R")
suppressPackageStartupMessages(library(dplyr))
data.table::setDTthreads(1L)
out <- "54_tissue/review"
ref <- "../reviews/gu_critique"
original <- function(file) read_tsv(file.path(ref,file))
fresh <- function(file) read_tsv(file.path(out,file))
checks <- list()
mouse <- fresh("mouse.tsv.gz")
summits <- fresh("summits.tsv.gz")
controls <- fresh("summit_effects.tsv")
checks$mouse <- compare_tables(mouse,original("mouse.tsv.gz"),"mouse",c("chrom","run","context_id"),
                               c("plus","minus"),1e-10,5.1e-10)
checks$summits <- compare_tables(summits,original("summits.tsv.gz"),"summits",c("support","i"),
                                grep("^GSM",names(summits),value=TRUE),1e-12,5.1e-10)
key <- c("support","panel","state","group","material","measure")
reference <- original("summit_effects.tsv")
checks$effects <- compare_tables(controls,reference,"effects",key,c("value","lo","hi","pair_min","pair_max"),1e-8,5.1e-9)
matched <- inner_join(controls,reference,by=key,relationship="one-to-one")
for (field in c("value","lo","hi"))
  stopifnot(all(sign(matched[[paste0(field,".x")]])==sign(matched[[paste0(field,".y")]])))
raw <- read_tsv("54_tissue/tables/genomic_strands_complete_sums.tsv.gz") %>%
  filter(rule=="either") %>% select(chrom,run,n,sum_plus,sum_minus)
recount <- mouse %>% group_by(chrom,run) %>%
  summarise(n=sum(n),sum_plus=sum(plus),sum_minus=sum(minus),.groups="drop")
checks$raw <- compare_tables(recount,raw,"304 sums",c("chrom","run"),c("sum_plus","sum_minus"),1e-8)
li <- read_tsv("44_valleys/tables/li_grid.tsv") %>% filter(mode=="P39Gu") %>% select(chrom,sites)
counts <- fresh("support_counts.tsv") %>% filter(support=="sorted_Li") %>% select(chrom,sites=eligible)
checks$li <- compare_tables(counts,li,"P39Gu coverage","chrom")
# The original logs printed the last two splits and total row/center sums.
early <- fresh("early_assignment.tsv")
for (j in 1:2) {
  file <- c("collect_initial.log","collect.log")[j]
  z <- readLines(file.path(ref,file))[4:5]
  prev <- read.table(text=sub("[.][.][.]","",z),col.names=c("ring_direction","row","center","early_only_21","early_only_22"))
  new <- early[early$definition==c("literal_ring","id_ring_and_ub")[j],names(prev)]
  checks[[file]] <- compare_tables(new,prev,file,"ring_direction")
}
stopifnot(all(fresh("historical/first_contrasts.tsv")$early_only==0))
# Verify the earlier 16 estimates and all three numbers for the 12
# Li-restricted comparisons directly against the other R chapters.
ring <- subset(read_tsv("46_ring_dna/tables/cross_gu.tsv.gz"),region=="core")
valley <- subset(read_tsv("44_valleys/tables/external_P39Gu.tsv.gz"),window=="core" & panel=="ring" & state=="early_only")
a <- subset(controls,support=="sorted" & group!="gain_minus_other")
b <- subset(controls,support=="sorted_Li")
stopifnot(nrow(a)==16L,nrow(b)==12L)
for (i in seq_len(nrow(a))) {
  z <- if (a$panel[i]=="ring") subset(ring,panel=="ring" & direction==a$group[i] & within=="any") else
     subset(ring,panel=="ub" & direction=="gain" & within=="ring" & stratum==a$group[i])
  field <- if (a$measure[i]=="WT") "WT" else paste0("delta_",a$measure[i])
  stopifnot(nrow(z)==1L)
  a$chapter_value[i] <- z[[field]]
}
b$category <- ifelse(b$group=="gain_minus_other","comparison","group")
b$measure <- paste0("Gu_",b$measure)
b$group <- ifelse(b$group=="other","R_below","R_gain")
b <- left_join(b,select(valley,category,group,measure,value,lo,hi),by=c("category","group","measure"),
               suffix=c("","_old"),relationship="one-to-one")
stopifnot(max(abs(a$value-a$chapter_value))<1e-5,max(abs(b$value-b$value_old),abs(b$lo-b$lo_old),abs(b$hi-b$hi_old))<1e-5)
write_precise(a,"verification/external/54q_ring.tsv")
write_precise(b,"verification/external/54q_valley.tsv")
save_comparison(do.call(rbind,checks),"verification/external/54opq.tsv")
