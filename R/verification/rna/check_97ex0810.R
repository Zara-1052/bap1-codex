# verification/rna/check_97ex0810.R
# Rscript verification/rna/check_97ex0810.R from research/R in mariner_env
# Intervals, eligibility, ID, coordinates, ranks, support and decisions
# must match. A different order of divisions or averaging admits 1e-11
# point absolute error for per-gene values and 1e-10 for the published
# aggregates (38k, 86ad and scale checks). Allow 5.01e-10 relative for
# the ten-digit composition table, 5.01e-13 for thirteen-digit levels.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
folder <- "97_explanations/tables"
chem <- "../investigations/discordance/results"
age <- "../investigations/gene_contacts/results"
read <- function(name) read.delim(file.path(folder,paste0(name,".tsv")))
readz <- function(name) read.delim(file.path(folder,paste0(name,".tsv.gz")))
records <- list()
eligibility <- readz("amount_eligibility")
pair <- readz("amount_by_pair")
before <- read.delim(file.path(chem,"composition.tsv"))

# 1. Count eligible intervals before filtering defined shares and
# verify individual effects, including exact IDs and missingness.
pair_labels <- c("F1","F2","M1","M2")
metrics <- c("M","H","T","S","F")
for (kind in c("genes","peaks")) {
  old <- read_parquet(file.path(chem,paste0(kind,"_chemistry.parquet")))
  if (kind=="genes") {
    result <- old %>% mutate(chosen=isolated & width>=50000)
    group_name <- "long_clear"
  } else {
    result <- old %>% mutate(chosen=Annotation=="K119ub_Up")
    group_name <- "Up"
  }
  result <- mutate(result,selected=chosen & clean_v2 & defined)
  fields <- c("row_id","chrom","start","end","Annotation","clean_v2","defined","chosen","selected")
  now <- filter(eligibility,unit==kind,eligible)
  records[[kind]] <- compare_tables(now[fields],result[fields],paste(kind,"eligibility"),"row_id")
  selected <- filter(result,selected)
  exact <- bind_rows(lapply(0:3,function(k) {
    x <- selected[paste0(metrics,k)]
    names(x) <- metrics
    data.frame(row_id=selected$row_id,pair=pair_labels[k+1],x)
  }))
  observed <- filter(pair,unit==kind)
  records[[paste0(kind,"_interval")]] <- compare_tables(observed[names(exact)],exact,
           paste(kind,"interval changes"),c("row_id","pair"),metrics,1e-11)
  ref <- filter(before,unit==kind,group==group_name,metric %in% metrics)
  stopifnot(all(ref$before==sum(now$before)),all(ref$n==sum(now$selected)))
  average <- filter(read("amount_means"),unit==kind) %>%
      tidyr::pivot_longer(all_of(metrics),names_to="metric",values_to="estimate") %>%
      dplyr::select(pair,metric,estimate) %>%
      tidyr::pivot_wider(names_from=pair,values_from=estimate)
  average$mean <- rowMeans(average[pair_labels])
  records[[paste0(kind,"_summary")]] <- compare_tables(average,ref[names(average)],
          paste(kind,"components"),"metric",c(pair_labels,"mean"),1e-10,5.01e-10)
}
# 2. Each exact gene and arm under each archived matching or
# accessibility restriction. Only a typed comparison requires F.
genes <- readz("same_gene_changes")
prior <- read_parquet(file.path(chem,"paired_genes.parquet"))
key <- c("gene","test","fold","chrom")
values <- c("M","H","T","F","control_T","control_H","den")
for (side in c("in","out")) {
  arm_name <- c("in"="inside",out="rest")[[side]]
  x <- genes[c(key,paste0(values,"_",side))]
  names(x) <- c(key,values)
  y <- subset(prior,arm==arm_name)[names(x)]
  records[[side]] <- compare_tables(x,y,paste("within genes",side),key,setdiff(values,"den"),1e-11)
}
counts <- read.delim(file.path(chem,"same_gene_counts.tsv"))
x <- read("same_gene_groups")
expected <- filter(counts,subset=="all") %>% transmute(test,fold,n,
        opposing=H_up_inside_down_out,reverse=H_down_inside_up_out) %>%
  inner_join(filter(counts,subset=="long") %>% transmute(test,fold,long_body=n),by=c("test","fold")) %>%
  inner_join(filter(counts,subset=="defined") %>% transmute(test,fold,typed=n),by=c("test","fold"))
records$groups <- compare_tables(x,expected,"gene groups",c("test","fold"))
effects <- read("same_gene_effects")
direct <- read.delim(file.path(chem,"same_gene_effects.tsv")) %>%
   filter(subset=="all") %>% mutate(metric=ifelse(arm=="gap",paste0("gap_",outcome),paste0(outcome,"_",arm))) %>%
   filter(metric %in% names(effects)) %>% dplyr::select(test,fold,n,metric,mean) %>%
   tidyr::pivot_wider(names_from=metric,values_from=mean)
records$matching <- compare_tables(effects,direct,"matched or restricted",c("test","fold"),
           setdiff(names(effects),c("test","fold","n")),1e-10)
# In the teaching example check the adult H value and numerator differences
# for every supported position through the independently decoded site table.
example <- readz("same_gene_example")
underlying <- read.delim("38_gene_contacts/examples/Kirrel3/site_counts.tsv.gz")
sites <- filter(underlying,offset>=8L)
at <- match(sites$pos,example$pos)
reference <- read.delim("38_gene_contacts/examples/Kirrel3/reference_CpGs.tsv.gz")
stopifnot(!anyNA(at),setequal(example$pos,reference$pos[reference$common]),
          setequal(sites$pos,reference$pos[reference$common & reference$selected_bin]),
          !anyDuplicated(example$pos))
# The 5 kb grid excludes positions outside selected bins. Check all of
# the gene's paired-arm sites separately from the underlying integer DNA.
p <- readRDS("01_measurements/sites/chr9.rds")
counts <- readRDS("01_measurements/counts/adult/chr9.rds")
k <- match(example$pos,p$pos)
stopifnot(!anyNA(k))
pct <- 100*counts[k,,"num_hmC"]/(counts[k,,"num_modC"]+counts[k,,"num_C"])
single <- readBin(writeBin(as.double(pct),raw(),size=4L),"double",length(pct),size=4L)
h <- as.matrix(example[paste0("H",8:15)])
stopifnot(all(h[cbind(at,sites$offset-7L)]==sites$h_pct))
records$gene_sites <- compare_tables(data.frame(pos=example$pos,H=h),
     data.frame(pos=example$pos,H=matrix(single,ncol=8,dimnames=list(NULL,colnames(h)))),
     "full Kirrel3 positions","pos")
stopifnot(max(abs(h[,5:8]-h[,1:4]-as.matrix(example[paste0("change_",8:11)])))<1e-11)

# 3. Match all tail memberships including cutoff ties and excluded
# middle bins. The two gene sets may overlap the earlier full bodies
# and gain-containing genes without being synonymous with either.
old <- read_parquet(file.path(age,"scale_weights.parquet")) %>% filter(reference=="ac20")
positions <- readz("activity_positions")
current <- positions %>% transmute(chrom,start,gene,
        between=(tier=="high")-(tier=="low"),within=high-low)
reference <- old %>% transmute(chrom,start,gene,between=sign(between),within=sign(within))
records$ranks <- compare_tables(current,reference,"position ranks",c("chrom","start","gene"))
all_genes <- readz("activity_membership")
stopifnot(setequal(all_genes$gene[all_genes$paired],unique(genes$gene[genes$test=="all"])),
          setequal(all_genes$gene[all_genes$long_body],filter(eligibility,unit=="genes",selected)$row_id),
          setequal(filter(all_genes,tier=="high")$gene,old$gene[old$between>0]))
samples <- read("activity_pools")
profile <- tidyr::pivot_longer(samples,all_of(metrics),names_to="mark",values_to="level")
earlier <- read.delim(file.path(age,"scale_libraries.tsv.gz")) %>%
    filter(scope=="all",reference=="ac20",scale=="between",statistic %in% c("low","high")) %>%
    transmute(label=paste0("between_",statistic),sample_id,mark,level,genes,positions=bins)
records$between <- compare_tables(filter(profile,startsWith(label,"between_"))[names(earlier)],earlier,
        "all positions between genes",c("label","sample_id","mark"),"level",1e-10,5.01e-13)
original <- read.delim(file.path(age,"fifth_samples.tsv.gz")) %>%
   filter(gene_rank=="ac20",local=="ac20",fifth==5,!startsWith(quantity,"difference")) %>%
   mutate(mark=sub(".*_","",quantity),side=sub("_.*","",quantity),
          label=ifelse(side=="all","between_high",paste0("local_",side))) %>%
   dplyr::select(label,mark,sample_id,genes,level=mean)
records$local <- compare_tables(filter(profile,label!="between_low",mark!="S")[names(original)],original,
       "all and local tails",c("label","mark","sample_id"),"level",1e-10,5.01e-13)
parts <- filter(read.delim(file.path(age,"scale_fifths_terms.tsv")),
       gene_rank=="ac20",local=="ac20",fifth==5,mass=="equal")
gap <- filter(read("activity_local_terms"),label=="local_gap")
records$terms <- compare_tables(gap[c("amount","composition")],parts[c("amount","composition")],
     "amount and share terms",NULL,c("amount","composition"),1e-10,5.01e-13)
h <- original %>% filter(mark=="H",label=="between_high") %>%
   mutate(age=ifelse(grepl("P12",sample_id),"P12","adult"),genotype=ifelse(grepl("ctrl",sample_id),"ctrl","mut"))
delta <- with(h,tapply(level,list(genotype,age),mean))
acquisition <- delta[,"adult"]-delta[,"P12"]
ratios <- data.frame(control=acquisition["ctrl"],mutant=acquisition["mut"],
          pct_of_control=100*acquisition["mut"]/acquisition["ctrl"],
          adult_level_ratio=100*delta["mut","adult"]/delta["ctrl","adult"])
records$ratio <- compare_tables(read("activity_fraction"),ratios,"acquisition fraction",NULL,names(ratios),1e-10)
save_comparison(bind_rows(records),"verification/rna/97ex0810.tsv")
