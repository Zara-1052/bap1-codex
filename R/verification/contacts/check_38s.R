# Rscript verification/contacts/check_38s.R
# All plotted numbers and both paired-arm denominators are checked.
# The 12-digit release allows 5.01e-12 relative error in the last
# printed digit. Per-gene means, t multipliers and symmetric differences
# use 1e-10 absolute. All gene memberships, signs and counts are exact.
source("verification/contacts/compare.R")
out <- "38_gene_contacts/tables/synthesis"
reference <- "../synthesis/data"
probes <- "verification/contacts/38_synthesis"
read_new <- function(key) fread(file.path(out,paste0(key,".tsv")))
checks <- list()
people <- read_new("arm_genes")
declared <- fread("38_gene_contacts/tables/review_gene_membership.tsv.gz")[test=="all" & subset=="defined"]
checks$eligibility <- check_columns(people[,.(gene,used=eligible)],declared,"paired share eligibility",
    "gene",fields="used")
observed <- read_new("arm_estimates")
checks$omissions <- check_columns(observed,fread(file.path(probes,"arms.tsv")),"independent omissions",
    c("arm","label"),tolerance=1e-10)
age <- read_new("gene_age")
components <- read_new("gene_components")
checks$age <- check_columns(age,fread(file.path(reference,"gene_age.tsv")),"age panel",c("stage","where"),
    tolerance=1e-10,relative=5.01e-12,exact=c("n","pool_df"))
checks$parts <- check_columns(components,fread(file.path(reference,"gene_components.tsv")),
    "components panel",c("arm","metric"),tolerance=1e-10,relative=5.01e-12,exact=c("n","positive","negative"))
values <- rbind(age[,.(arm=where,label=paste0("age_",stage),n,estimate=effect,lo,hi,pool_lo,pool_hi,F1,F2,M1,M2)],
    components[,.(arm,label=metric,n,estimate=mean,lo=ge_lo,hi=ge_hi,pool_lo,pool_hi,F1,F2,M1,M2)])
checks$summary <- check_columns(observed,values,"first-principles estimates",c("arm","label"),
    tolerance=1e-10,exact="n")
dots <- read_new("gene_age_points")
checks$dots <- check_columns(dots,melt(age,id.vars=c("where","stage"),
    measure.vars=c("F1","F2","M1","M2"),variable.name="pair",value.name="change"),
    "individual dots",c("where","stage","pair"))
stopifnot(all(dots$x > -.57 & dots$x < 1.57),all(dots$change > -2.05 & dots$change < 1.03))
recurrence <- read_new("arm_recurrence")
stopifnot(all(people$gene==recurrence$gene),sum(recurrence$rises_only_inside)==502L,
          sum(recurrence$falls_only_inside)==61L)
# The original reports a Welch interval after averaging the genes. A
# second independent model from the direct measurements uses unpaired
# P12 groups with a sex covariate and four matched adult contrasts.
intervals <- read_new("arm_age_intervals")
development <- fread("../reviews/synthesis_gene_check/results/development.tsv")
comparison <- development[test=="all" & metric=="H" & where=="difference" & stage=="interaction",
    .(estimate=mean,lo=pool_lo,hi=pool_hi,pool_df)]
checks$welch <- check_columns(intervals[method=="original"],comparison,"P12 suffix pairing",tolerance=1e-10)
direct <- readRDS("38_gene_contacts/tables/direct_regions.rds")[test=="all"]
p12 <- direct[,lapply(.SD,mean),by=arm,.SDcols=paste0("PH",0:7)]
v <- as.numeric(p12[arm=="inside",-1])-as.numeric(p12[arm=="rest",-1])
pair <- data.frame(mutant=rep(0:1,each=4),male=rep(c(0,0,1,1),2))
fit <- lm.fit(model.matrix(~male+mutant,pair),v)
checks$adjusted <- check_columns(intervals[method=="sex_adjusted"],
    data.table(P12=unname(fit$coefficients[3]),P12_se=sqrt(sum(fit$residuals^2)/5/2),P12_df=fit$df.residual),
    "unpaired P12 sex adjustment",tolerance=1e-11,exact="P12_df")
access <- read_new("arm_accessible")
prior <- fread("../reviews/synthesis_gene_check/results/geography.tsv")[
    test=="ATAC" & arm=="difference" & metric=="H" & subset %in% c("all","same_gene_unrestricted"),
    .(label=ifelse(subset=="all","ATAC","same_genes"),n,estimate=mean,lo=ge_lo,hi=ge_hi)]
checks$ATAC <- check_columns(access,prior,"same genes with and without accessibility",
    "label",tolerance=1e-10,exact="n")

# Inspect the text in both actual PDFs, including repeated +0.17
# labels, and the three rows and confidence interval in the brief.
pdf_text <- function(path,page=1L) {
    s <- system2("pdftotext",c("-f",page,"-l",page,"-layout",path,"-"),stdout=TRUE)
    gsub("−","-",s,fixed=TRUE)
}
signs <- function(lines) sort(unlist(regmatches(lines,gregexpr("[+-][0-9]+[.][0-9]{2}",lines))))
new <- pdf_text("38_gene_contacts/figures/gene_chemistry.pdf")
old <- pdf_text("../synthesis/figures/gene_chemistry.pdf")
stated <- sort(sprintf("%+.2f",c(age$effect,components[metric %in% c("H","H_amount","H_composition"),mean],
                              intervals[method=="original",estimate])))
stopifnot(identical(signs(old),stated),identical(signs(new),stated))
brief <- pdf_text("../Synthesis.pdf",2L)
rows <- read_new("gene_brief")
in_table <- grep("^[ ]*(Total modified CG|5mCG|5hmCG)[ ]+[+-][0-9]",brief,value=TRUE)
stopifnot(identical(signs(in_table),sort(sprintf("%+.2f",unlist(rows[,.(inside,rest,difference)],use.names=FALSE)))))
for (v in c(intervals[method=="original",c(estimate,lo,hi)],access$estimate)) {
    stopifnot(any(grepl(sprintf("%.2f",v),brief,fixed=TRUE)))
}
cat("Verified the eleven plotted labels and all nine adult impact cells.\n")
write_comparisons(checks,"38s.tsv")
