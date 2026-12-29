# 90_genotype/section_90j_rna_counts.R
# Are reads missing from exons 6–12 and do any connect exon 5 to exon 13?
# Unit  exact 25-mer hit and distinct read per feature, per RNA library
# Inputs  90h dictionary and 90i candidate FASTQ records. For missing
#          P11/P12 inputs only, use the retained integer feature counts.
# Outputs  90_genotype/tables/{rna_candidates,rna_hits}.tsv.gz plus
#          rna_features.tsv and rna_counts.tsv
# Working directory  research/R. Rscript 90_genotype/section_90j_rna_counts.R

source("90_genotype/rna_words.R")
out <- "90_genotype/tables"
screen <- file.path(out,"reads")
probes <- file.path(out,"probes")
early_counts <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna/results/rna/rna_kmer_features.tsv"
inputs <- fread(file.path(screen,"registry.tsv"))
complete <- fread(file.path(screen,"completed.tsv"))
dictionary <- fread(file.path(probes,"bap1_kmer_map.tsv"))
cre_long <- readLines(file.path(probes,"cre_kmers.txt"))
cre_short <- readLines(file.path(probes,"cre_probes22.txt"))
stopifnot(!anyDuplicated(dictionary$kmer))

# 90j.1  Keep mate identity. A read pair can count twice --------------------
# Only the sequence is searched. The prefilter retained complete records
# so read names remain available for a second, fragment-level check.
requested <- inputs[required==TRUE]
stopifnot(nrow(complete)==nrow(requested),!anyDuplicated(complete,by=c("library","mate")))
read_mate <- function(job) {
    id <- job$name
    f <- job$destination
    finished <- complete[library==id & mate==job$mate]
    stopifnot(nrow(finished)==1L,finished$selected_sha256==digest::digest(file=f,algo="sha256"))
    if (!finished$candidates) return(NULL)
    x <- fread(f,header=FALSE,sep="\t",quote="",col.names=c("header","seq","plus","quality"))
    stopifnot(nrow(x)==finished$candidates,all(nchar(x$seq)==nchar(x$quality)),
              all(startsWith(x$header,"@")),all(startsWith(x$plus,"+")))
    x[,.(library=id,mate=job$mate,header,seq,spot=sub(" .*","",substring(header,2L)))]
}
reads <- rbindlist(lapply(seq_len(nrow(requested)),function(i) read_mate(requested[i])))
reads[,record:=.I]
print(reads[library=="RNAseqLateCtrl6",.(record,mate,spot,read_length=nchar(seq))][1:3])

# 90j.2  A read can span a boundary, so allow several features --------------
# Use every overlapping word for exon coverage but count one read once per
# feature. Count Cre separately with each dictionary. Empty matches after
# filtering the sequence stay visible in the candidate table.
all_25 <- lapply(reads$seq,words,k=25L)
index <- rep(reads$record,lengths(all_25))
text <- unlist(all_25,use.names=FALSE)
feature <- dictionary$feature[match(text,dictionary$kmer)]
keep <- !is.na(feature)
hits <- data.table(record=index[keep],library=reads$library[index[keep]],
                   offset=sequence(lengths(all_25))[keep]-1L,feature=feature[keep],kmer=text[keep])
reads[,bap1:=record %in% hits$record]
reads[,cre25:=record %in% index[text %in% cre_long]]
all_22 <- lapply(reads$seq,words,k=22L)
short_hit <- unlist(all_22,use.names=FALSE) %in% cre_short
reads[,cre22:=record %in% rep(record,lengths(all_22))[short_hit]]
print(reads[,.(bap1=sum(bap1),cre25=sum(cre25),cre22=sum(cre22),other=sum(!bap1 & !cre25 & !cre22)),by=library])
print(hits[feature=="junc_5_13"][1:4])
write_precise(reads,file.path(out,"rna_candidates.tsv.gz"))
write_precise(hits,file.path(out,"rna_hits.tsv.gz"))

# 90j.3  Keep the missing P11/P12 step explicit ---------------------------
# The two early-mate hit streams and read names are absent. Per-feature
# counts allow recomputation of exon ratios and junction tests, but the
# number of distinct reads across all features is not identifiable.
libraries <- unique(inputs[,.(library=name,accession,stage,condition,available)])
fresh <- hits[,.(reads=uniqueN(record),kmer_hits=.N),by=.(library,feature)]
missing <- libraries[available==FALSE]
if (nrow(missing)) {
    stopifnot(all(missing$stage=="p12"))
    supplied <- fread(early_counts)[library %in% missing$library,
               .(library,feature,reads,kmer_hits)]
    stopifnot(nrow(supplied)==nrow(missing)*uniqueN(dictionary$feature))
    fresh <- rbind(fresh,supplied)
}
stopifnot(!anyDuplicated(fresh,by=c("library","feature")))
features <- dictionary[,.(kmers=.N%/%2L),by=feature]
panel <- libraries[,.(feature=features$feature,kmers=features$kmers),by=.(library,accession,stage,condition,available)]
panel[fresh,on=.(library,feature),`:=`(reads=i.reads,kmer_hits=i.kmer_hits)]
setnafill(panel,fill=0L,cols=c("reads","kmer_hits"))
panel[startsWith(feature,"exon_"),exon:=as.integer(sub("exon_","",feature))]
panel[!is.na(exon),depth:=kmer_hits/kmers]
panel[,floxed:=exon %in% 6:12]
print(panel[library=="RNAseqLateCtrl6",.(feature,kmers,reads,kmer_hits,depth)])
write_precise(panel,file.path(out,"rna_features.tsv"))

# 90j.4  Divide by distinct words in one orientation -----------------------
# The reference weights a longer exon more heavily. The junction read
# count is separate from both the floxed and non-floxed depth sums.
logbook <- panel[!is.na(exon),.(floxed_kmer_hits=sum(kmer_hits[floxed]),
                    other_kmer_hits=sum(kmer_hits[!floxed]),floxed_depth=sum(kmer_hits[floxed])/sum(kmers[floxed]),
                    other_depth=sum(kmer_hits[!floxed])/sum(kmers[!floxed])),
                    by=.(library,accession,stage,condition,available)]
logbook[,floxed_vs_other_depth:=floxed_depth/other_depth]
unique_reads <- reads[,.(selected_reads=sum(bap1)),by=library]
logbook[unique_reads,on="library",selected_reads:=i.selected_reads]
splice <- dcast(panel[is.na(exon)],library~feature,value.var="reads")
setnames(splice,names(splice)[-1],paste0(names(splice)[-1],"_reads"))
summary <- merge(logbook,splice,by="library",all=TRUE)
summary[,frac_5_13_of_exon5_out:=junc_5_13_reads/(junc_5_13_reads+junc_5_6_reads)]
print(summary[,.(library,available,selected_reads,floxed_vs_other_depth,junc_5_13_reads,junc_5_6_reads)])
write_precise(summary,file.path(out,"rna_counts.tsv"))
cat("Saved feature assignments in",out,"for",sum(summary$available),"fresh and",
    sum(!summary$available),"count-supplied libraries\n")
