# Rscript verification/contacts/check_97g0507.R from research/R
# Gene, site and donor membership, strand minima and counts are exact.
# Preserve chapter 38 precision of 1e-10 absolute plus 5.01e-12 relative
# for direct arm averages, chromosome intervals and twelve-digit summaries.
source("verification/contacts/compare.R")
source("shared/formats.R")
review <- "../reviews/synthesis_gene_check/results"
study <- "../investigations/gene_contacts/results"
read <- function(name,dir="97_gene_discussion/tables") fread(file.path(dir,name))
checks <- list()
prior <- as.data.table(read_parquet(file.path(review,"direct_regions.parquet")))
all <- prior[test=="all" & fold=="all"]
arms <- dcast(all,gene+gene_id+chrom~arm,value.var="sites")
setnames(arms,c("inside","rest"),c("inside_sites","rest_sites"))
m <- as.matrix(all[,paste0("M",0:7),with=FALSE])
h <- as.matrix(all[,paste0("H",0:7),with=FALSE])
all[,positive:=apply(h+m,1,min)>0]
expected <- dcast(all,gene~arm,value.var="positive")
setnames(expected,c("inside","rest"),c("inside_positive","rest_positive"))
expected[,defined:=inside_positive & rest_positive]
checks$genes <- check_columns(read("peak_genes.tsv.gz"),merge(arms,expected,by="gene"),
                               "peak and rest membership","gene")
effects <- read("peak_effects.tsv")
age <- read("peak_age.tsv")
source_age <- read("development.tsv",review)[test=="all"]
expected <- source_age[stage!="interaction" & (metric=="H" | metric=="T" & stage=="adult"),
   .(arm=where,measure=ifelse(metric=="H",stage,"total"),genes=n,points=mean,ge_lo,ge_hi,F1,F2,M1,M2)]
checks$age <- check_columns(effects,expected,"ages and four observed pairs",c("arm","measure"),
                            tolerance=1e-10,relative=5.01e-12,exact="genes")
ref <- source_age[stage=="interaction" & metric=="H",
                 .(arm=where,change=mean,welch=pool_df,lo=pool_lo,hi=pool_hi)]
checks$original <- check_columns(age[method=="suffix_pairs"],ref,"historical age comparison","arm",
                                  tolerance=1e-10,relative=5.01e-12)
revised <- read("arm_age_intervals.tsv","38_gene_contacts/tables/synthesis")[method=="sex_adjusted",
             .(young=P12,adult,change=estimate,welch=pool_df,lo,hi)]
checks$adjusted <- check_columns(age[method=="sex_adjusted" & arm=="difference"],revised,
                               "sex-adjusted sensitivity",tolerance=1e-10)
geo <- read("geography.tsv",review)
baseline <- geo[test=="all" & fold=="all" & subset=="all" & metric=="control_T",.(arm,control=mean)]
checks$control <- check_columns(effects[measure=="total"],baseline,"adult control levels","arm",
                               tolerance=1e-10,relative=5.01e-12)
ref <- dcast(geo[test=="all" & fold=="all" & subset=="defined" &
  metric %in% c("H","F","H_amount","H_composition") & arm!="difference"],arm~metric,value.var="mean")
checks$components <- check_columns(read("peak_components.tsv"),ref,"positive denominators","arm",
                                    tolerance=1e-10,relative=5.01e-12)
reference <- geo[test=="ATAC" & fold=="all" & metric=="H" & subset %in% c("all","same_gene_unrestricted"),
    .(arm,selection=ifelse(subset=="all","ATAC","all"),genes=n,effect=mean,lo=ge_lo,hi=ge_hi)]
checks$levels <- check_columns(read("accessible_effects.tsv"),reference,"ATAC effects",
                               c("arm","selection"),tolerance=1e-10,relative=5.01e-12,exact="genes")
eligible <- prior[test %in% c("ATAC","all") & fold=="all"]
eligible[,value:=rowMeans(.SD[,5:8,with=FALSE])-rowMeans(.SD[,1:4,with=FALSE]),.SDcols=paste0("H",0:7)]
paired <- dcast(eligible,gene+gene_id+arm+chrom~test,value.var=c("sites","value"))[!is.na(sites_ATAC)]
setnames(paired,c("sites_ATAC","sites_all","value_ATAC","value_all"),c("ATAC_sites","all_sites","ATAC","all"))
checks$accessible <- check_columns(read("accessible_genes.tsv.gz"),paired,"ATAC memberships",
  c("gene","arm"),tolerance=1e-10,relative=5.01e-12,exact=c("ATAC_sites","all_sites"))

# Shared donors and independent AND across all strand and library tests.
donors <- read("deep_EM_evoC.tsv","../investigations/cohorts/results")
linked <- donors[,.(mice=.N,tags=paste(sort(tag),collapse=",")),
                  by=.(sample,em_sample,sex,batch,condition)]
checks$mice <- check_columns(read("shared_mice.tsv"),linked,"adult donor groups","sample")
old <- as.data.table(read_parquet(file.path(study,"chemistry_sites.parquet")))[EM==TRUE]
depths <- grep("^(ctrl|mut)_.*_n$",names(old),value=TRUE)
stopifnot(length(depths)==16L)
old[,minimum:=apply(as.matrix(.SD),1,min),.SDcols=depths]
old[,usable:=background & ac20_q==5 & ac20_tail!=0 & minimum>=1]
old[,both_sides:=sum(usable & ac20_tail>0)>0 & sum(usable & ac20_tail<0)>0,by=gene]
old[,include:=usable & both_sides]
old[,side:=fcase(ac20_tail>0,"high",ac20_tail<0,"low",default="middle")]
old[,top_gene:=ac20_q==5]
selection <- read("EM_selection.tsv.gz")
checks$sites <- check_columns(selection,old,"all shared CpGs",c("chrom","pos"),fields=names(selection))
used <- read("EM_positions.tsv.gz")
checks$selected <- check_columns(used,old[include==TRUE,.(chrom,start,pos,gene,side)],
                                "paired sites",c("chrom","pos"))
matched <- read("matched_chemistries.tsv")
reference <- read("chemistry_check.tsv",study)[assay=="EM" & panel=="random" & minimum==1 &
  samples=="all" & ranking=="ac20" & weight=="paired_genes" & group=="top" & measure %in% matched$measure]
checks$em <- check_columns(matched,reference,"matched sites and genomic intervals","measure",
  fields=names(matched),tolerance=1e-10,relative=5.01e-12,exact=c("genes","high_sites","low_sites"))
write_comparisons(checks,"97g0507.tsv")
