# Rscript verification/contacts/check_39w58.R
# The original QC outputs have three or one decimal places. The summary
# tables use six or five significant digits. Preserve printed precision
# and the decisions of all recorded intervals, including interactions.
source("verification/contacts/compare.R")
out <- "39_trans/tables/zhao"
old <- "../reviews/opus_audit/astra_trans"
read <- function(name) fread(file.path(out,paste0(name,".tsv")),na.strings=c("NA",""))
check <- list()
read_log <- function(name) {
    lines <- readLines(file.path(old,"logs",paste0(name,".log")))
    selected <- grep("^library\\t|^(adult|P13)_(ctrl|mut)_M[1-3]\\t",lines,value=TRUE)
    stopifnot(length(selected)==13)
    fread(text=paste(selected,collapse="\n"))
}
labels <- read("genotype_labels")
sex <- read("sex_check")[!grepl("_ds_",library)]
check$genotype <- check_columns(labels,read_log("bap1_hic_genotype"),"raw genotype assay","library",
                     tolerance=.000500001,exact=c("cre_chimera_pairs","atoh1_x_chr8_median_bg"))
libraries <- read("libraries")[primary==TRUE]
stopifnot(all(labels$total==libraries[labels,on="library",total]))
old_sex <- read_log("sex_check")
check$coverage <- check_columns(sex,old_sex,"cis coverage ratio","library",
    fields=c("X_per_bin_over_chr19_per_bin","chrY_cis_contacts"),tolerance=.000500001,exact="chrY_cis_contacts")
check$y <- check_columns(sex,old_sex,"chrY per million","library",fields="chrY_cis_per_million",tolerance=.0500001)
check$quality <- check_columns(read("library_quality"),fread(file.path(old,"results/library_quality.tsv")),
                        "earlier quality","library",tolerance=1e-12,relative=5.01e-6)
for (name in c("dilution","tf_slopes","tf_slope_intervals","calibrated_development","scenario_interactions")) {
    x <- read(name)
    y <- fread(file.path(old,"verify/results",paste0(name,".tsv")))
    keys <- c("tf","panel",switch(name,dilution="s_version",calibrated_development="slope_from",
                            scenario_interactions="scenario", "age"))
    check[[name]] <- check_columns(x,y,name,keys,tolerance=1e-10,relative=5.01e-5,exact="df")
    idx <- x[y,on=keys,which=TRUE]
    for (field in setdiff(names(y),keys)) stopifnot(identical(sign(x[[field]][idx]),sign(y[[field]])))
}
# Statements available only in the log. Require all displayed numbers
# as complete rows, except the two ages' slope trailing zeroes.
initial <- read("initial_dilution")
text <- readLines(file.path(old,"logs/dilution.log"))
for (k in seq_len(nrow(initial))) {
    x <- initial[k]
    row <- text[startsWith(text,paste0(x$group," "))]
    stopifnot(length(row)>0)
    if (x$field=="pref_enh") {
        label <- with(x,sprintf(paste0("%s P13 trans frac %.4f adult %.4f; scenario noise share of P13 trans %.3f; ",
                  "P13 enh pref %.3f -> scenario %.3f; adult %.3f; enh dev change under scenario %+.1f%% (observed %+.1f%%)"),
                  group,t,t0,share,p13,adjusted,late,scenario,observed))
    } else {
        label <- with(x,sprintf("%s   gene-dense: P13 %.3f -> scenario %.3f; adult %.3f; gene dev change under scenario %+.1f%% (observed %+.1f%%)",
                  group,p13,adjusted,late,scenario,observed))
    }
    if (!label %in% text) stop(label)
    cat("Matched",label,"\n")
}
ols <- read("quality_ols")
for (k in seq_len(nrow(ols))) {
    x <- ols[k]
    row <- text[startsWith(text,paste0(x$age," spearman("))]
    stopifnot(length(row)==1L,grepl(sprintf("rho %.3f",x$rho),row,fixed=TRUE),
              grepl(sprintf("geno coef %.4f (%+.2f%%)",x$genotype,x$genotype_pct),row,fixed=TRUE),
              grepl(paste("trans_frac coef",round(x$slope,3)),row,fixed=TRUE))
}
within <- read("within_p13")[tf!="tf_masked_over_total"]
v <- readLines(file.path(old,"verify/logs/dilution.log"))
for (k in seq_len(nrow(within))) {
    x <- within[k]
    label <- with(x,sprintf("P13 within-genotype: %s slope log2 pref per unit tf %.3f, r %.3f (n=6, 4 residual df)",tf,slope,r))
    stopifnot(label %in% v,x$residual_df==3L)
    cat("Original text has four df after centering, three after fitting the slope.",label,"\n")
}
write_comparisons(check,"39w58.tsv")
