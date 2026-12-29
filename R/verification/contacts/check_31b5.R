# Rscript verification/contacts/check_31b5.R
# Compare each of the three transfers in both ages. Preserve every eligible
# bin, label, decision and available value. Allow 1e-11 absolute for the
# weighted rank-one sums over many chromosome pairs and 1e-12 elsewhere.
source("verification/contacts/compare.R")
folder <- "31_panels/tables/homer"
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool")
paper <- file.path(lab,"paper/Figure1_domain_remodeling/results")
original <- file.path(lab,"cooltools/mark_saddle/dev_comparison/results")
high <- fread(file.path(folder,"top_positions.tsv"))
transferred <- fread(file.path(folder,"top_after_transfer.tsv"))
empty <- list()
flag <- fread(file.path(folder,"flagged_region.tsv"))
checks <- list()
hashes <- list()
for (stage in c("P13","adult")) {
    name <- paste0("compartment_switch_differential_",stage,"_25kb")
    d <- fread(file.path(folder,paste0(stage,"_compartment_tests.tsv.gz")),na.strings="NA")
    ranks <- fread(file.path(folder,"partner_correlations.tsv"))[age==stage & definition=="HOMER"]
    for (version in c("ttest","release","paper")) {
        path <- if (version=="ttest") file.path(original,paste0(name,".ttest_bak.csv")) else
                file.path(if (version=="paper") paper else original,paste0(name,".csv"))
        raw <- fread(path,na.strings="NA")
        hashes[[path]] <- data.table(stage,version,path,sha256=digest::digest(file=path,algo="sha256"))
        if (version=="ttest") {
            # In the earlier transfer the literal string nan represented
            # a blank source gene. Record its exact keys before comparison.
            empty[[stage]] <- raw[gene=="nan",.(stage,chrom,start,earlier_name=gene)]
            stopifnot(identical(which(d$gene==""),which(raw$gene=="nan")))
            raw[gene=="nan",gene:=""]
            setnames(raw,c("p","padj"),c("p_ttest","padj_ttest"))
            prior <- copy(raw)
        }
        key <- paste(stage,version)
        values <- setdiff(names(raw),c("aff_ctrl","aff_mut","d_affinity"))
        checks[[key]] <- check_columns(d,raw,key,fields=values,tolerance=1e-12,exact=c("start","p","padj"))
        checks[[paste(key,"trans")]] <- check_columns(d,raw,paste(key,"trans"),
            c("chrom","start"),c("aff_ctrl","aff_mut","d_affinity"),tolerance=1e-11)
        stopifnot(identical(d$earlier_call,raw$padj_ttest<.05))
        if (version=="ttest") next
        stopifnot(identical(d$call,raw$padj<.05),identical(sign(d$dPC1),sign(raw$dPC1)))
        complete <- is.finite(raw$dPC1) & is.finite(raw$d_affinity)
        checks[[paste(key,"rho")]] <- check_columns(ranks,
                data.table(n=sum(complete),missing=sum(!complete),pearson=cor(raw$dPC1[complete],raw$d_affinity[complete])),
                paste(key,"correlation"),tolerance=1e-11,exact=c("n","missing"))
        top <- raw[padj<.05][order(-abs(dPC1))][1:12]
        test_high <- prior[raw$padj<.05][order(-abs(dPC1))][1:12]
        checks[[paste(key,"first ordering")]] <- check_columns(high[age==stage],test_high,paste(key,"before transfer"),
            fields=c("chrom","start","dir","dPC1","d_affinity","dK27me3","dK27ac","gene"),
            tolerance=1e-11,exact="start")
        checks[[paste(key,"top")]] <- check_columns(transferred[age==stage],top,paste(key,"top twelve"),
            fields=c("chrom","start","dir","dPC1","d_affinity","dK27me3","dK27ac","gene"),
            tolerance=1e-11,exact="start")
        region <- raw[chrom=="chr10" & start>=105e6 & start<113e6]
        selected <- region[,.(n=.N,original_first=dir[1],mean_delta=mean(dPC1),
              mean_affinity=mean(d_affinity,na.rm=TRUE),max_abs=max(abs(dPC1)),
              rank=sum(abs(raw$dPC1)>=max(abs(dPC1))),family=nrow(raw))]
        checks[[paste(key,"region")]] <- check_columns(flag[age==stage],selected,paste(key,"chr10"),
                 tolerance=1e-11,exact=c("n","rank","family"))
    }
}
write_precise(rbindlist(empty),"verification/contacts/31b5_empty_genes.tsv")
write_precise(rbindlist(hashes),"verification/contacts/31b5_hashes.tsv")
write_comparisons(checks,"31b5.tsv")
