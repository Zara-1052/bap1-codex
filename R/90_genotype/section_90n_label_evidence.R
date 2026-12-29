# 90_genotype/section_90n_label_evidence.R
# Which assays support the assigned Bap1 labels, and where is precision limited?
# Unit  one labeled library or three-mouse pool with its assay-specific interval
# Inputs  01 sample records, 20a dates, 90b–g coverage, 90l Cre and 90m RNA
# Outputs  90_genotype/tables/{label_evidence,label_release,label_versions,
#          changed_labels,possible_shared_animals}.tsv
# Working directory  research/R. Rscript 90_genotype/section_90n_label_evidence.R

source("90_genotype/rna_words.R")
source("90_genotype/pool_scenarios.R")
out <- "90_genotype/tables"
pool_dir <- "01_measurements/tables"
dates <- "20_fragments/tables/public_metadata.tsv"
dna <- fread(file.path(out,"retention.tsv"))
rna <- fread(file.path(out,"rna_retention.tsv"))
rna_raw <- fread(file.path(out,"rna_continuous.tsv"))
rna_old <- fread(file.path(out,"rna_provisional.tsv"))
dna_marker <- fread(file.path(out,"cre_marker_evoc.tsv"))
map_marker <- fread(file.path(out,"cre_marker_hic.tsv"))
rna_marker <- fread(file.path(out,"cre_libraries.tsv"))
focus <- "RNAseqLateCtrl6"
pilot_target <- .218

# 90n.1  Resolve donor identities before interpreting a pooled result ------
# Adult evoC and deep EM share mice. The earlier animals have cage and
# mouse labels. Do not infer individual Hi-C identities from M1–M3.
adult <- fread(file.path(pool_dir,"adult_evoC.tsv"))
early <- fread(file.path(pool_dir,"P12_evoC.tsv"))
deep <- fread(file.path(pool_dir,"deep_EM_evoC.tsv"))
donors <- rbind(
    adult[,.(assay="evoC_CG",n_mice=.N,mice=paste(tag,collapse=",")),by=.(library=sample)],
    early[,.(assay="evoC_CG",n_mice=.N,mice=paste0(mouse_label," (cage ",cage_suffix,")",collapse=";")),
          by=.(library=sample_id)],
    deep[,.(assay="deep_EMseq_CH_features",n_mice=.N,
            mice=paste0(paste(tag,collapse=",")," (same mice as ",sample[1],")")),by=.(library=em_sample)])
stopifnot(all(donors$n_mice==3L),!anyDuplicated(donors,by=c("assay","library")))
print(donors[grepl("3193",mice)])
public <- fread(dates,colClasses="character")
id <- public[public_name==focus]
same <- public[sex==id$sex & birth_date==id$birth_date & collection_date==id$collection_date,
               .(public_name,run_accession,collection_date,birth_date,sex)]
print(same)
write_precise(same,file.path(out,"possible_shared_animals.tsv"))

# 90n.2  Retain each assay's native units and historical rounding -----------
# Approximate RNA reads only for the sparse rule. The zero-coverage WGBS
# library has no log interval. In the earlier table its reference is blank.
join_assays <- function(rna_input,release) {
    d <- dna[,.(assay,stage,library,label,core,flank,ref_core,ref_flank,retention,ret_lo,ret_hi,
               pooled_labelled_mut_retention)]
    r <- rna_input[,.(assay,stage,library,label,core=floxed_kmer_hits/77,flank=other_kmer_hits/77,
               retention,ret_lo,ret_hi,pooled_labelled_mut_retention,junc_5_13_reads,junc_5_6_reads,
               bam_floxed_vs_other_depth,bam_junction_5_13_fragments,
               het_expected_5_13_reads,p_observed_or_fewer_5_13_if_het)]
    x <- rbind(d,r,fill=TRUE)
    if (release) {
        # Both inputs to the descriptive classification passed through
        # four-significant-digit tables. RNA "read" units were derived later.
        for (key in c("retention","ret_lo","ret_hi","pooled_labelled_mut_retention",
                      "bam_floxed_vs_other_depth","het_expected_5_13_reads","p_observed_or_fewer_5_13_if_het"))
            set(x,j=key,value=reported(x[[key]]))
        x[assay=="pilot_WGBS_CG" & core==0,`:=`(ref_core=NA_real_,ref_flank=NA_real_)]
    }
    x[,`:=`(mice="",n_mice=1L)]
    x[donors,on=.(assay,library),`:=`(mice=i.mice,n_mice=i.n_mice)]
    x[startsWith(assay,"pilot_"),`:=`(mice=sub(".*_","",library),pooled_labelled_mut_retention=pilot_target)]
    x
}
release <- join_assays(rna,TRUE)
direct <- join_assays(rna_raw,FALSE)
provisional <- join_assays(rna_old,TRUE)

# 90n.3  Compute the decision in each library --------------------------------
# A mutant interval containing both intact and recombined values is sparse.
# A pool with one intact mouse or a single heterozygous mouse is the
# next alternative to exclude. Assume equal contribution within a pool.
inside <- function(value,lo,hi) !is.na(lo) & lo<=value & value<=hi
compatible <- function(rho,n,lo,hi) {
    s <- retention_scenarios(rho)
    if (n==1L) s <- s[c("intact","single_het_cre","recombined")]
    else s <- s[names(s)!="single_het_cre"]
    s <- s[inside(s,lo,hi)]
    paste(sprintf("%s=%.2f",names(s),s),collapse=";")
}
classify <- function(table,rule) {
    d <- copy(table)
    d[,`:=`(mutant_alternative=ifelse(n_mice==3,(2*pooled_labelled_mut_retention+1)/3,
                                              (1+pooled_labelled_mut_retention)/2),
            control_alternative=ifelse(n_mice==3,(2+pooled_labelled_mut_retention)/3,
                                               (1+pooled_labelled_mut_retention)/2))]
    d[,`:=`(intact=inside(1,ret_lo,ret_hi),recombined=inside(pooled_labelled_mut_retention,ret_lo,ret_hi),
            intact_member=inside(mutant_alternative,ret_lo,ret_hi),
            deleted_member=inside(control_alternative,ret_lo,ret_hi))]
    d[,sparse:=is.na(ret_lo) | (intact & recombined)]
    if (rule=="width") d[ret_hi/ret_lo>10,sparse:=TRUE]
    if (rule=="ten") d[core<10,sparse:=TRUE]
    if (rule=="twenty") d[core<20,sparse:=TRUE]
    d[,call:=fcase(sparse,"sparse",
        label=="control" & !intact,"discordant",
        label=="control" & intact,"consistent",
        label=="mutant" & intact,"discordant",
        label=="mutant" & !intact & intact_member,"consistent_low_precision",
        label=="mutant" & !intact & !intact_member,"consistent",
        default="uninformative")]
    d[assay=="nuclear_RNA" & label=="control" & junc_5_13_reads>0,call:="discordant"]
    d[assay=="nuclear_RNA" & label=="mutant" & junc_5_13_reads==0 & call=="consistent",
      call:="consistent_low_precision"]
    d[,scenarios_not_excluded:=mapply(compatible,pooled_labelled_mut_retention,n_mice,ret_lo,ret_hi)]
    d
}
final <- classify(release,"twenty")
continuous <- classify(direct,"twenty")
versions <- rbindlist(list(provisional=classify(provisional,"width"),width_all=classify(release,"width"),
                      minimum10=classify(release,"ten"),minimum20=final,unrounded=continuous),idcol="version")
changed <- versions[,.(n_calls=uniqueN(call),n_scenarios=uniqueN(scenarios_not_excluded)),
                    by=.(assay,stage,library)][n_calls>1 | n_scenarios>1]
print(versions[changed,on=.(assay,stage,library),.(version,library,assay,call,scenarios_not_excluded)])
write_precise(versions,file.path(out,"label_versions.tsv"))
write_precise(changed,file.path(out,"changed_labels.tsv"))

# 90n.4  The Cre marker is a separate column, not a Bap1 genotype ----------
# The audit flagged RNA controls at five distinct sequences and Hi-C
# controls at ten trans counts. Document the 22-mer follow-up alongside
# the historical 25-mer flag, without inferring the genotype of Ctrl6.
markers <- rbindlist(list(
    dna_marker[,.(assay,stage,library,ratio=atoh1_ratio)],
    map_marker[,.(assay,stage,library,trans=trans_atoh1_x_chr8ins)],
    rna_marker[,.(assay="nuclear_RNA",stage="adult",library,raw,distinct,reads,distinct_frag)]),fill=TRUE)
attach_markers <- function(x) {
    z <- merge(x,markers,by=c("assay","stage","library"),all=TRUE)
    stopifnot(nrow(z)==nrow(x),!anyDuplicated(z,by=c("assay","stage","library")))
    z[,flag:=label=="control" & ((!is.na(distinct) & distinct>=5) | (!is.na(trans) & trans>=10))]
    z[,cre_marker:=fcase(!is.na(ratio),sprintf("Atoh1-window coverage ratio %.3f",reported(ratio)),
                        !is.na(trans),sprintf("Atoh1 x chr8 insertion trans contacts %d",as.integer(trans)),
                        !is.na(raw),sprintf("P1 cre reads (both mates) %d, distinct sequences %d",raw,distinct),
                        default="")]
    z
}
calls <- attach_markers(final)
evidence <- attach_markers(continuous)
print(calls[, .N,by=call])
print(calls[flag==TRUE,.(library,retention,ret_lo,ret_hi,junc_5_13_reads,raw,reads,distinct_frag)])
write_precise(calls,file.path(out,"label_release.tsv"))
write_precise(evidence,file.path(out,"label_evidence.tsv"))
cat("Saved",nrow(calls),"library rows with separate marker evidence in",out,"\n")
