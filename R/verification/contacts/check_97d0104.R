# Rscript verification/contacts/check_97d0104.R from research/R
# Assignment, support, complete cases and signs are exact. Use the chapter
# 38 bounds of 1e-10 for descriptive statistics, 1e-9 for weighted ranks
# and 1e-8 for predictions with independent centering in each fold.
source("verification/contacts/compare.R")
source("shared/formats.R")
dir <- "97_contact_discussion/tables"
old <- "../investigations/gene_contacts/results"
read <- function(file,root=dir) fread(file.path(root,file))
parquet <- function(name,columns=NULL) as.data.table(read_parquet(file.path(old,paste0(name,".parquet")),columns))
checks <- list()
keys <- c("chrom","start","gene")
grid <- parquet("grid",keys)
scale <- parquet("scale_input")
counts <- grid[,.(positions=.N),by=.(chrom,gene)]
counts[,covariance:=positions>=6]
counts[,prediction:=gene %in% scale$gene]
checks$counts <- check_columns(read("gene_support.tsv.gz"),counts,"gene populations",c("chrom","gene"))
partition <- read("covariance.tsv")
measure <- read("anatomy.tsv",old)[sample=="six" & weight=="gene"]
ref <- dcast(measure[mark %in% partition$mark],mark+genes+bins~stat,value.var="mean")
ci <- measure[stat=="share_between",.(mark,low=100*lo,high=100*hi)]
ref <- merge(ref,ci,by="mark")
ref[,percent_between:=100*share_between]
checks$cov <- check_columns(partition,ref,"covariance decomposition","mark",
                             fields=names(partition),tolerance=1e-10,exact=c("genes","bins"))
rna <- parquet("rna_5kb")
samples <- read("rna_bams.tsv",old)$sample
checks$lib <- check_columns(read("RNA_libraries.tsv"),
  data.table(sample=samples,assigned_here=colSums(as.matrix(rna[,..samples]))),"recounted libraries","sample")
positions <- read("RNA_positions.tsv.gz")
checks$pos <- check_columns(positions,scale[,.(chrom,start,gene,F1,F2,T1,T2,ac10,ac14,ac20,RNA,
                               control_count=RNA_c,positions=bin_count)],"prediction positions",keys,
                             tolerance=1e-10,exact=c("control_count","positions"))
gains <- read("prediction_gain.tsv")
scores <- read("scale_q2.tsv",old)[scope=="all" & weight=="gene" & before=="P12" &
                                    after %in% gains$test & outcome %in% gains$outcome,
                                    .(level,outcome,test=after,units,genes,gain=score)]
checks$gains <- check_columns(gains,scores,"held-out Q2 increase",c("level","outcome","test"),
                               tolerance=1e-8,exact=c("units","genes"))

# Recreate membership from the original maps using normalized differences
# instead of thresholds on sums. Include every triplet and tie rule.
sets <- readRDS(file.path(dir,"partner_ids.rds"))
controls <- parquet("triples")
shared <- parquet("shared_grid")
choice <- function(d,age,group) {
  x <- function(arm) rowMeans(as.matrix(d[,paste(age,group,paste0("M",1:3),"ice_area",arm,sep="_"),with=FALSE]))
  same <- x("same")
  other <- x("other")
  ifelse(same+other==0,0,(same-other)/(same+other))
}
p13 <- choice(controls,"P13","ctrl")
bins <- cut(p13,breaks=c(-1.1,-1/3,-.2,0,.2,1/3,1.1),labels=FALSE)
for(k in 0:5) stopifnot(identical(sets[[paste0("range",k)]],which(bins==k+1)))
votes <- sapply(c("P13","adult"),function(age) {
  choice(shared,age,"ctrl")< -.2 & choice(shared,age,"mut")< -.2
})
stopifnot(identical(sets$other,which(p13<0)),all(sets$all_four==shared$id[rowSums(votes)==2]+1))
size <- read("partner_ranks.tsv")[assignment=="pooled"]
fields <- c("rho_same","rho_other","rho_gap","closer")
prior <- rbind(read("repeat_grid.tsv",old)[group %in% names(sets)],
        read("mutant_response.tsv",old)[group=="all_four" & condition=="other_1.5"],fill=TRUE)
pairs <- dcast(prior[stat %in% fields & target %in% c("T","F")],
                group+target+rows+genes~stat,value.var="value")
checks$ranks <- check_columns(size,pairs,"crossed rank estimates",c("group","target"),
                                tolerance=1e-9,exact=c("rows","genes"))
matched <- read("exact.tsv","../reviews/synthesis_partner_check/results")[
  selection=="strong" & matching=="lag" & target %in% c("F","T","FminusT")]
contrasts <- read("matched_partners.tsv")
checks$matched <- check_columns(contrasts,matched,"matched opposite choices",c("target","favored"),
                                 fields=names(contrasts),tolerance=1e-9)
chosen <- read("reference_triplets.tsv.gz")
reference <- parquet("reference_residuals",c("chrom","start","raw_T1"))
used <- controls[p13< -.2,.(row=which(p13< -.2),chrom,focal,partner,center,same,other)]
for(arm in c("center","same","other")) {
  locations <- data.table(chrom=used$chrom,start=used[[arm]]*5000)
  index <- reference[locations,on=.(chrom,start),which=TRUE]
  set(used,j=paste0(arm,"_measured"),value=is.finite(reference$raw_T1[index]))
}
used[,complete:=center_measured & same_measured & other_measured]
checks$complete <- check_columns(chosen,used,"complete residual comparisons","row")
adjusted <- read("reference_effects.tsv")
prior <- read("reference_comparisons.tsv",old)[group=="P13_other15" & model %in% adjusted$model &
                                stat=="rho_gap" & target %in% adjusted$target]
checks$residual <- check_columns(adjusted,prior,"adjusted rank gaps",c("model","target"),
  fields=names(adjusted),tolerance=1e-9,exact=c("rows","genes"))
write_comparisons(checks,"97d0104.tsv")
