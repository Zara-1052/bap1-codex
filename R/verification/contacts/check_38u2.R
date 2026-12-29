# Rscript verification/contacts/check_38u2.R
# Compare every selected strand and both exposure choices. Integers and
# assignments exact. For a float32 percentage bounded by 100 the largest
# half step is 3.82e-6. Keep the former 5e-6 bound. Direct double means
# and chromosome limits use 1e-10 plus the %.13g export allowance.
source("verification/contacts/compare.R")
base <- "38_gene_contacts/tables"
out <- file.path(base,"synthesis")
evidence <- "verification/contacts"
calls <- readRDS(file.path(out,"paired_strands.rds"))
z <- readRDS(file.path(base,"chemistry_sites.rds"))
old <- readRDS(file.path(base,"strand_counts.rds"))
panel <- readRDS("56_direction/tables/em_panel.rds")
ev <- readRDS("58_evoc/tables/strands.rds")
em <- readRDS("57_em/tables/paired.rds")
stopifnot(nrow(z)==531775L,sum(z$EM)==28680L,sum(z$pilot)==511140L)
checks <- list()
# Reconnect all the 38j strand records to independently translated 56,
# 57 and 58, including the fields that did not enter this selected test.
checks$panel <- check_columns(panel,old$panel,"regenerated 56a panel")
stopifnot(identical(dim(ev),dim(old$evoc)),
          identical(dimnames(ev)[[4]],dimnames(old$evoc)[[4]]))
for (j in 1:16) {
    stopifnot(all(ev[,,,j]==old$evoc[,,,j]))
}
for (id in em$samples) {
    stopifnot(all(em$depth[,id,]==old$em[,,"n",id]),
              all(em$methylated[,id,]==old$em[,,"mod",id]))
}
cat(length(ev),"evoC and",length(old$em),"EM integers reconnected\n")
pilot <- as.data.table(calls$pilot)
checks$pilot <- check_columns(pilot,z,"four original Bismark files",fields=names(pilot))
y <- calls$deep
stopifnot(identical(y$row,which(z$EM)),
          identical(y$pos,panel$pos0[calls$panel_row]),identical(y$chrom,panel$chrom[calls$panel_row]))
fields <- setdiff(names(y),"row")
checks$deep <- check_columns(y,z[z$EM],"redecoded deep EM and pooled evoC",
     fields=fields,exact=setdiff(fields,paste0("T",8:15)),tolerance=5e-6)
recount <- fread(file.path(out,"pilot_recount.tsv"))
log <- readLines("../synthesis/logs/chemistry_source.log")
for (j in seq_len(nrow(recount))) {
    item <- recount[j]
    expected <- sprintf("Bismark direct %s %d rows; %d calls at selected sites matched.",
                       item$sample,item$rows,item$calls)
    stopifnot(expected %in% log)
}
rank <- fread(file.path(out,"assay_ranks.tsv.gz"))
i <- rank[z,on=.(gene,chrom,start),which=TRUE]
stopifnot(!anyNA(i),length(i)==nrow(z))
for (name in c("ac20","P21ratio")) {
    label <- paste0(name,"_tail")
    stopifnot(all(z[[label]]==rank[[label]][i]),
              all((z[[paste0(name,"_q")]]==5L)==rank[[paste0(name,"_top")]][i]))
}
membership <- readRDS(file.path(out,"assay_pairs.rds"))
earlier <- readRDS(file.path(base,"chemistry_membership.rds"))
stats <- list()
for (key in names(membership)) {
    fields <- strsplit(key," ",fixed=TRUE)[[1]]
    comparison <- fields[1]
    ranking <- fields[2]
    original <- if (startsWith(comparison,"matched") | startsWith(comparison,"cross")) {
        paste("WGBS dyad",comparison)
    } else {
        paste("EM",sub("[13]$","",comparison),sub("^[a-z]+","",comparison))
    }
    selected <- membership[[key]]$sites
    unpaired <- membership[[key]]$unpaired
    stopifnot(!anyDuplicated(selected$row),!any(unpaired %in% selected$row))
    for (label in c("top","rest")) {
        member <- earlier[[original]][[paste(ranking,"paired_genes",label)]]
        high <- selected[side>0 & top==(label=="top"),row]
        low <- selected[side<0 & top==(label=="top"),row]
        stopifnot(identical(high,member$high),identical(low,member$low))
        stats[[paste(key,label)]] <- data.table(comparison,ranking,group=label,
            genes=uniqueN(z$gene[high]),high_sites=length(high),low_sites=length(low))
    }
}
support <- rbindlist(stats)
write_precise(support,file.path(evidence,"38u2_support.tsv"))
observed <- fread(file.path(out,"assay_contrasts.tsv"))
recorded <- fread(file.path(evidence,"38_synthesis/chemistry.tsv"))
keys <- c("comparison","ranking","group","measure")
checks$omitted <- check_columns(observed,recorded,"all 19 chromosome omissions",keys,tolerance=1e-10)
checks$support <- check_columns(observed[measure %in% c("EM","WGBS") & group!="top_minus_rest"],
    support,"paired site counts",keys[1:3])
for (version in c("connected","original")) {
    f <- if (version=="connected") base else "../investigations/gene_contacts/results"
    reference <- fread(file.path(f,"chemistry_check.tsv"))[weight=="paired_genes" & (
        (assay=="EM" & measure %in% c("EM","evoC","EM_minus_evoC")) |
        (assay=="WGBS" & panel=="dyad" & samples!="all_four" & measure %in% c("WGBS","evoC","evoC_female")))]
    reference[,comparison:=ifelse(assay=="EM",paste0(panel,minimum),samples)]
    for (data in list(observed,reference)) data[,outside:=lo>0 | hi<0]
    checks[[version]] <- check_columns(observed,reference,paste(version,"high-low gaps"),keys,
        c("genes","high_sites","low_sites","gap","lo","hi","outside"),
        tolerance=1e-10,relative=5.01e-13,exact=c("genes","high_sites","low_sites"))
}
precision <- fread(file.path(out,"assay_precision.tsv"))[measure=="integer_evoC"]
old <- observed[measure=="evoC"]
compare <- merge(precision,old,by=keys[1:3],suffixes=c("_direct","_release"))
compare[,shift:=gap_direct-gap_release]
compare[,decision_shift:=(lo_direct>0 | hi_direct<0)!=(lo_release>0 | hi_release<0)]
compare[,sign_shift:=sign(gap_direct)!=sign(gap_release)]
write_precise(compare,file.path(evidence,"38u2_rounding.tsv"))
print(compare[,.(n=.N,largest=max(abs(shift)),signs=sum(sign_shift),decisions=sum(decision_shift))])
stopifnot(!any(compare$decision_shift),!any(compare$sign_shift))
write_comparisons(checks,"38u2.tsv")
