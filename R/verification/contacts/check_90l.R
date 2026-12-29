# Rscript verification/contacts/check_90l.R
source("verification/contacts/compare.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
out <- "90_genotype/tables"
read <- function(f) fread(file.path(out,f))
prior <- file.path(study,"results/rna")
other <- file.path(study,"verify/results")
a <- read("cre_by_mate.tsv")
b <- fread(file.path(prior,"cre_rna_counts.tsv"),header=FALSE,sep="\t",
           col.names=c("library","mate","status","raw25"))
stopifnot(all(b$status %in% c("0 0","0 1")))
checks <- list(check_columns(a,b,"25-mer matches",keys=c("library","mate"),fields="raw25"))
library <- read("cre_libraries.tsv")
checks$raw <- check_columns(library,fread(file.path(prior,"cre_rna_distinct.tsv")),"25-mer sequences",keys="library")
long <- read("rna_candidates.tsv.gz")[library=="RNAseqLateCtrl6" & cre25==TRUE]
for (m in 1:2) {
    x <- readLines(file.path(prior,"cre_reads_ctrl6",paste0("RNAseqLateCtrl6_",m,".cre.txt")))
    checks[[paste0("mate",m)]] <- check_columns(long[mate==m],data.table(seq=x),paste("Ctrl6 mate",m))
}
short <- fread(file.path(other,"cre_stream_status.tsv"),header=FALSE,sep="\t",
              col.names=c("time","library","mate","codes","raw22"))
stopifnot(all(grepl("zcat=0 paste=0 grep=[01]",short$codes)))
checks$short <- check_columns(a,short,"22-mer matches",keys=c("library","mate"),fields="raw22")
placement <- fread(file.path(out,"cre_placement.tsv"),na.strings="NA")
checks$positions <- check_columns(placement,fread(file.path(other,"cre_reads_all.tsv"),na.strings="NA"),
    "every mapped read and extension",keys=c("library","mate","spot"))
lines <- readLines(file.path(study,"verify/logs/cre_reads.log"))
report <- fread(text=paste(lines[2:(which(lines=="")[1]-1)],collapse="\n"),sep="\t")
library[,`:=`(orf_range=paste0("(",first,", ",last,")"),
       `flowcell:lane`=paste0("{'",flowcell,":",lane,"': ",reads,"}"))]
checks$fragments <- check_columns(library[reads>0],report,"fragment grouping",keys="library")
shared <- read("cre_shared.tsv")
cross <- grep("^shared by ",readLines(file.path(study,"verify/logs/shared_and_depth.log")),value=TRUE)
checks$cross <- check_columns(data.table(seq=sort(unique(shared$seq))),data.table(seq=sort(sub(".*: ","",cross))),
                              "shared read sequences")
write_comparisons(checks,"90l.tsv")
