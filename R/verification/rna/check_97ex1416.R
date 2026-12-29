# verification/rna/check_97ex1416.R
# Rscript verification/rna/check_97ex1416.R from research/R in mariner_env
# Direct observed proportions permit 1e-10 pp, 44g and 44m summaries
# 2e-10 absolute, plus 5.1e-10 relative for ten-digit text. Follow
# 34v2 and 34x2 with 1e-11 absolute on raw and 1e-8 on adjusted terms.
# All masks, signs, denominators and feasibility decisions are exact.
suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("verification/core/compare.R")
data.table::setDTthreads(1L)
out <- "97_explanations/tables"
read <- function(name) read.delim(file.path(out,paste0(name,".tsv")))
dnmt <- "../investigations/cerebellar_dnmt/results"
valleys <- "../investigations/valleys/results"
k36 <- "../investigations/contacts/results"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
checks <- list()

# 1. Direct percent per observed dyad with both or either strand.
screens <- read("deletion_screens")
means <- read("deletion_means")
group_names <- unique(screens$group)
prior <- read.delim(file.path(dnmt,"support.tsv.gz")) %>%
   filter(mode=="observed",group %in% group_names,sample %in% screens$sample)
values <- read.delim(file.path(dnmt,"splits.tsv.gz"),check.names=FALSE) %>%
  filter(mode=="observed",metric=="T",group %in% group_names,sample %in% screens$sample) %>%
  tidyr::pivot_longer(all_of(c("11","12","21","22")),names_to="screen",values_to="modified_pct") %>%
  mutate(screen=as.integer(screen))
prior <- inner_join(prior,values,by=c("mode","group","sample","screen"),relationship="one-to-one")
checks$observed <- compare_tables(screens,prior[names(screens)],"whole cerebellum screens",
    c("group","sample","screen"),"modified_pct",1e-10,5.1e-10)
effects <- read.delim(file.path(dnmt,"effects.tsv.gz")) %>%
    filter(mode=="observed",group %in% group_names,metric=="T",sample %in% names(means)) %>%
    dplyr::select(group,sample,value) %>% tidyr::pivot_wider(names_from=sample,values_from=value)
checks$dnmt <- compare_tables(means,effects,"whole cerebellum deletion","group",
            setdiff(names(means),"group"),1e-10,5.1e-10)
stopifnot(all(effects$difference<0),all(means$difference<0))

# 2. Preserve all four held-screen assignments, including the peaks
# that were already inside an adult low-modification region.
elig <- read.delim(file.path(out,"summit_eligibility.tsv.gz"))
tag <- c("panel","row","chrom","center")
full <- read_parquet(file.path(valleys,"fate_assignments.parquet"))
sites <- read_parquet(file.path(work,"retained/ring_dna/properties.parquet"),
        columns=c(tag,"ring_direction",grep("^core_",names(elig),value=TRUE)))
matched <- inner_join(filter(full,cut==30,panel=="ring"),filter(sites,ring_direction=="gain"),by=tag) %>%
           mutate(selected=state %in% c("retained_part","no_remnant"))
checks$ring <- compare_tables(elig,matched[names(elig)],"summits",c(tag,"cut","early","late"))
x <- read("summit_levels")
ref <- read.delim(file.path(valleys,"fate_splits.tsv.gz")) %>% filter(cut==30,panel=="ring",
    group=="R_gain",state=="early_only") %>% transmute(early,late,n,P12_ctrl=core_total_P12_ctrl,
      P12_mut=core_total_P12_mut,adult_ctrl=core_total_adult_ctrl,adult_mut=core_total_adult_mut,
      P12=core_total_P12,adult=core_total_adult)
checks$levels <- compare_tables(x,ref,"401 bp DNA",c("early","late"),names(x)[4:9],2e-10,5.1e-10)
signal <- read("summit_chromatin")
library <- read("summit_libraries")
select_assay <- function(name) read.delim(file.path(valleys,paste0("base_raw_",name,".tsv.gz"))) %>%
    filter(model=="observed",window=="near",filter=="unique",assay %in% signal$assay,statistic %in% signal$statistic)
prior <- select_assay("libraries") %>% mutate(included=sample!="SRR37101533")
checks$libraries <- compare_tables(library,prior,"nearby library signals",c("sample","assay","statistic"),
                      c("value","min_split","max_split"),2e-10,5.1e-10)
target <- select_assay("effects") %>% transmute(assay,statistic,controls=n_ctrl,mutants=n_mut,difference=delta,lo,hi)
checks$histone <- compare_tables(signal,target,"1,001 bp and focal contrasts",c("assay","statistic"),
                      c("difference","lo","hi"),2e-10,5.1e-10)
idx <- match(paste(signal$assay,signal$statistic),paste(target$assay,target$statistic))
for (f in c("difference","lo","hi")) stopifnot(all(sign(signal[[f]])==sign(target[[f]][idx])))

# 3. Confirm each corner using independent qcut assignments and the
# earlier measured response, including sparse outcomes and zero weights.
source <- read_parquet(file.path(work,"retained/contacts/context25.parquet"),columns=c("chrom","start",
     "adult_total_response","all_CAC_diff","all_CAC_n","adult_ub_response","adult_k36me2_meanrank",
     "adult_k36me2_response"))
pd <- reticulate::import("pandas",convert=FALSE)
q <- function(x,n) as.integer(array_from_file(pd$qcut(pd$Series(x),as.integer(n),labels=FALSE)$to_numpy()))+1L
grid <- source %>% transmute(chrom,start,typed=adult_total_response,CAC=all_CAC_diff,
    coverage=all_CAC_n,ub5=q(adult_ub_response,5),level5=q(adult_k36me2_meanrank,5),
    change5=q(adult_k36me2_response,5),ub3=q(adult_ub_response,3),level3=q(adult_k36me2_meanrank,3))
rank <- read.delim(file.path(out,"k36_ranks.tsv.gz"))
checks$grid <- compare_tables(rank,grid,"K36 assignments",c("chrom","start"),c("typed","CAC"),1e-11)
x <- read("k36_interactions")
status <- read("k36_support")
earlier <- read.delim(file.path(k36,"k36_balance_support.tsv")) %>%
    filter(mark=="pooled",balance %in% .env$status$balance)
checks$status <- compare_tables(status[names(earlier)],earlier,"K36 overlap",c("n_quantiles","mark","balance"),
    setdiff(names(earlier),c("n_quantiles","mark","balance","status")),1e-8,5.1e-10)
before <- read.delim(file.path(k36,"k36_effects.tsv")) %>%
   filter(spec %in% c("pooled","shift"),outcome=="adult_total_response") %>%
   transmute(analysis=ifelse(spec=="pooled","level_fifths","change_fifths"),
        high_K=U_shift_high_K,low_K=U_shift_low_K,interaction=difference)
checks$raw <- compare_tables(filter(x,analysis %in% before$analysis)[names(before)],before,
  "H3K36me2 level or change","analysis",names(before)[2:4],1e-11,5.1e-10)
cells <- read("k36_cells")
thirds <- read.delim(file.path(k36,"k36_unadjusted_groups.tsv")) %>%
    filter(n_quantiles==3L,outcome=="all_CAC_diff") %>% transmute(arm=c("HH","HL","LH","LL")[group+1L],observed=n,points=mean)
checks$thirds <- compare_tables(filter(cells,analysis=="CAC_thirds")[names(thirds)],thirds,"raw CAC","arm",
                   "points",1e-11,5.1e-10)
adjusted <- read.delim(file.path(k36,"k36_balance_effects.tsv")) %>%
  filter(n_quantiles==3,mark=="pooled",outcome=="all_CAC_diff",balance %in% .env$status$balance) %>%
  transmute(analysis=paste0("CAC_",balance),HH,HL,LH,LL,interaction)
checks$balanced <- compare_tables(filter(x,analysis %in% adjusted$analysis)[names(adjusted)],adjusted,
      "weighted CAC","analysis",names(adjusted)[-1],1e-8,5.1e-10)
positive <- read_parquet(file.path(work,"retained/contacts/k36_balance.parquet")) %>%
    filter(n_quantiles==3,mark=="pooled",balance %in% .env$status$balance)
support <- positive %>% group_by(balance,arm) %>%
    summarise(positive=n(),.groups="drop") %>%
    transmute(analysis=paste0("CAC_",balance),arm,positive)
checks$positive <- compare_tables(filter(cells,analysis %in% support$analysis)[names(support)],support,
       "windows with positive weight",c("analysis","arm"))
third <- subset(read.delim(file.path(k36,"k36_unadjusted.tsv")),n_quantiles==3 & outcome=="all_CAC_diff")
prior <- bind_rows(before,adjusted,data.frame(analysis="CAC_thirds",interaction=third$value))
stopifnot(all(sign(x$interaction)==sign(prior$interaction[match(x$analysis,prior$analysis)])))
save_comparison(bind_rows(checks),"verification/rna/97ex1416.tsv")
