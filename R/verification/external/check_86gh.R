# Rscript verification/external/check_86gh.R
# Exact counts and all signs. Allow 1e-12 for printed odds intervals
# and 5.01e-8 relative for prior eight-digit core estimates.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("86_chemical_balance/pool_changes.R")
legacy <- "../reviews/final/coordinates"
current <- function(name) read_tsv(file.path(chemistry_tables,paste0(name,".tsv")))
labels <- c(mc="M",hmc="H",modc="T")
tests <- list()
expected <- read_tsv(file.path(legacy,"adult_peaks_calls.tsv")) %>%
  filter(family=="updated") %>% transmute(peak=group,term=unname(labels[mark]),n,positive,negative,up,down)
tests$calls <- compare_tables(current("peak_counts"),expected,"peak calls",c("peak","term"))
odds <- read_tsv(file.path(legacy,"adult_peaks_enrichment.tsv")) %>% filter(family=="updated",
          subset=="all",group=="K119ub_Up") %>%
          transmute(term=unname(labels[mark]),agree,n,ref_agree,ref_n,OR,lo,hi)
tests$enrichment <- compare_tables(current("peak_odds"),odds,"odds","term",c("OR","lo","hi"),1e-12)
x <- subset(current("peak_odds"),term=="T")
claim <- sprintf("%s/%s",format(x$agree,big.mark=","),format(x$n,big.mark=","))
statement <- sprintf("%s/%s",format(x$ref_agree,big.mark=","),format(x$ref_n,big.mark=","))
numbers <- sprintf("%.2f [%.2f, %.2f]",x$OR,x$lo,x$hi)
for (path in c("../SYNTHESIS.md","../synthesis/code/brief.py")) {
  text <- readLines(path)
  stopifnot(any(grepl(claim,text,fixed=TRUE) & grepl(statement,text,fixed=TRUE) & grepl(numbers,text,fixed=TRUE)))
}
cat(claim,statement,numbers,"\n")
d <- read_tsv("../investigations/discordance/results/effects.tsv.gz") %>%
   filter(mask=="windows",spec=="raw_U",model=="frozen",zone=="core",outcome %in% c("adult_M","adult_H","adult_T","adult_share"))
ref <- d %>% filter(comparison=="KR_vs_Ac") %>%
   transmute(outcome,Ac_minus_KR= -effect,lower= -genome_hi,upper= -genome_lo,
             pool_lower= -pool_hi,pool_upper= -pool_lo) %>%
   rename(genome_lo=lower,genome_hi=upper,pool_lo=pool_lower,pool_hi=pool_upper) %>%
   left_join(select(filter(d,comparison=="KR"),outcome,KR=effect),by="outcome") %>%
   left_join(select(filter(d,comparison=="Ac"),outcome,Ac=effect),by="outcome")
tests$direction <- compare_tables(current("core_reversal"),ref,"reverse difference","outcome",
                                        setdiff(names(ref),"outcome"),1e-10,5.01e-8)
old <- subset(read_tsv("../reviews/final/rna/equal_n.tsv"),model=="adjusted" & per_group==5L)
count <- bind_rows(lapply(split(old,list(old$scope,old$criterion),drop=TRUE),function(data) {
  e <- data$n[data$id=="early"]
  a <- data$n[startsWith(data$id,"adult_")]
  stopifnot(length(e)==1L,length(a)==21L)
  data.frame(data[1,c("scope","criterion")],subsets=length(a),low=min(a),middle=median(a),high=max(a),
             early=e,higher=sum(a>e))
}))
tests$equal <- compare_tables(current("RNA_thresholds"),count,"RNA threshold comparison",c("scope","criterion"))
save_comparison(do.call(rbind,tests),"verification/external/86gh.tsv")
