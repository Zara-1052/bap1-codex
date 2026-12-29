# 97_meeting/section_97mt06_genes_and_peaks.R
# Does more 5mCG always mean more modified CG?
# Unit: one adult full-width ubiquitin peak or one isolated long gene.
# Inputs: 09a effects on restored peaks and 86a paired-pool gene effects.
# Outputs: tables/{peak_odds,peak_omissions,gene_balance}.tsv,
# peak_directions.tsv.gz and long_gene_members.tsv.gz.
# Working directory: research/R
# Rscript 97_meeting/section_97mt06_genes_and_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/pool_changes.R")
out <- "97_meeting/tables"
fits <- read.delim("09_endpoint_effects/tables/adult_peaks_effects.tsv.gz")
genes <- read_chemistry("genes")
alpha <- .05
minimum_width <- 50000L

# 1. HTML 7 uses the fitted direction and a supported DNA change. Peaks
# below the histone cutoff form the reference, including those with a
# small estimated histone change. Keep supported decreases visible.
directions <- fits %>% filter(mark %in% c("mc","modc")) %>%
    transmute(row_id,chrom,zero_based_start,exclusive_end,Annotation,mark,beta,q,
        called_up=q<alpha & beta>0, called_down=q<alpha & beta<0,
        included=Annotation %in% c("K119ub_Up","K119ub_Invariant"))
stopifnot(!anyDuplicated(directions[c("row_id","mark")]),!anyNA(directions$called_up))
print(count(directions,mark,Annotation,included,called_up,called_down))
write_precise(directions,file.path(out,"peak_directions.tsv.gz"))

# 2. Freeze calls before leaving out a chromosome. Report the log-odds
# jackknife on the ratio scale. Repeated peaks on one chromosome move
# together. The interval does not quantify replication across mice.
contrast <- function(mark_name,omit="none") {
    x <- filter(directions,mark==mark_name,included,chrom!=omit)
    gain <- x$Annotation=="K119ub_Up"
    a <- sum(gain & x$called_up)
    b <- sum(gain & !x$called_up)
    c <- sum(!gain & x$called_up)
    d <- sum(!gain & !x$called_up)
    data.frame(mark=mark_name,omit,alpha,up=a,n=a+b,down=sum(gain & x$called_down),
        reference=c,reference_n=c+d,odds=(a/b)/(c/d))
}
print(contrast("modc"))
omissions <- bind_rows(lapply(c("modc","mc"),function(k)
    bind_rows(lapply(c("none",autosomes),function(chr) contrast(k,chr)))))
intervals <- omissions %>% group_by(mark) %>%
    summarise(m=sum(omit!="none"),se=sqrt((m-1)^2/m)*sd(log(odds[omit!="none"])),
              half=qt(.975,m-1)*se,.groups="drop")
odds <- filter(omissions,omit=="none") %>% left_join(intervals,by="mark") %>%
    mutate(lower=odds*exp(-half),upper=odds*exp(half))
print(odds)
write_precise(odds,file.path(out,"peak_odds.tsv"))
write_precise(omissions,file.path(out,"peak_omissions.tsv"))

# 3. HTML 11 switches to genes. In each of four adult pairs 86a splits
# the change in M = S(1−F), with S = M + H and F = H/S. The amount
# term is change in S times one minus mean F. The composition term is
# minus mean S times the change in F. Give each selected gene one vote.
members <- genes %>% transmute(gene_id,name,chrom,start,end,
    long=width>=minimum_width,clean_v2,isolated,defined,
    use=long & clean_v2 & isolated & defined,
    M=pool_mean(genes,"M"),H=pool_mean(genes,"H"),T=pool_mean(genes,"T"),
    amount=pool_mean(genes,"amount"),composition=pool_mean(genes,"composition"))
print(count(members,long,clean_v2,isolated,defined,use))
kept <- filter(members,use)
print(head(kept))
stopifnot(!anyDuplicated(kept$gene_id),max(abs(kept$M-kept$amount-kept$composition))<1e-10)
balance <- kept %>% summarise(n=n(),across(c(M,H,T,amount,composition),mean)) %>%
    mutate(untyped=T-M-H)
print(balance)
write_precise(members,file.path(out,"long_gene_members.tsv.gz"))
write_precise(balance,file.path(out,"gene_balance.tsv"))
cat("Saved calls, denominators and classified contributions in",out,"\n")
