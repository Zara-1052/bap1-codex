# Rscript verification/contacts/check_38s3.R
# The initial listing used Welch's t with independent age groups and
# double-precision H/(H+M). All signs and IDs are exact. Use 1e-10
# for means, Welch limits and sums of these decimal fractions.
source("verification/contacts/compare.R")
folder <- "38_gene_contacts/tables/synthesis"
observed <- function(file) fread(file.path(folder,paste0(file,".tsv.gz")))
reference <- function(file) fread(file.path("verification/contacts",paste0("38s3_",file)))
checks <- list()
x <- fread(file.path(folder,"arm_age_intervals.tsv"))[method!="sex_adjusted"]
x[,female:=as.integer(method %in% c("reverse_female","reverse_both"))]
x[,male:=as.integer(method %in% c("reverse_male","reverse_both"))]
checks$paired <- check_columns(x,reference("intervals.tsv"),"all P12 pairings",c("female","male"),tolerance=1e-10)
stopifnot(round(min(x$lo),4)==1.4753, round(max(x$hi),4)==1.9510,
          all(round(x$estimate,4)==1.7132))
signs <- observed("share_signs")
checks$shares <- check_columns(signs,reference("signs.tsv.gz"),"typed genes and signs","gene",tolerance=1e-10)
stopifnot(nrow(signs)==2237L,sum(signs$both_shares_lower)==1297L,sum(signs$opposed)==783L,
          sum(signs$opposed & signs$both_shares_lower)==505L)
groups <- observed("accessible_regions")
checks$accessibility <- check_columns(groups,reference("arms.tsv.gz"),
    "gene alignment and both arms",c("selection","gene"),tolerance=1e-10)
show <- groups[,.(genes=.N,inside=mean(inside),rest=mean(rest),gap=mean(gap)),by=selection]
print(show)
stopifnot(show[selection=="same_genes",round(inside,3)]==.453,
          show[selection=="same_genes",round(rest,3)]== -1.636,
          show[selection=="ATAC",round(inside,3)]==.459,
          show[selection=="ATAC",round(rest,3)]==.338)
dev <- fread("38_gene_contacts/tables/development.tsv")[metric=="H" & test=="all" & stage=="interaction"]
stopifnot(all(round(dev[where=="rest",c(mean,pool_lo,pool_hi)],3)==c(-1.524,-1.941,-1.108)),
          all(round(dev[where=="inside",c(mean,pool_lo,pool_hi)],3)==c(.189,-.067,.444)))
write_comparisons(checks,"38s3.tsv")
