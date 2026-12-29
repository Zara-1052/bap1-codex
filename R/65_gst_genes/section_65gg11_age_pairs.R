# 65_gst_genes/section_65gg11_age_pairs.R
# Does a larger mutant age difference persist without selecting both peak lists for gains?
# Unit    A GST age test, a common genomic interval or a chosen overlap pair.
# Inputs  65gc07 measured-depth age reports. Effect sign is adult minus young.
# Outputs 65_gst_genes/tables/age_{count_denominators.tsv,exact_common.tsv.gz,
#         status_exact_joint.tsv,legacy_overlap_pairs.tsv.gz,paired_fold_sensitivity.tsv,
#         all_partners.tsv.gz,orientation.tsv}.
# From research/R in mariner_env run
# Rscript 65_gst_genes/section_65gg11_age_pairs.R

suppressPackageStartupMessages(library(GenomicRanges))
source("65_gst_genes/gene_inputs.R")
ctrl <- read_gst("release_agectrl.rds")$report
mut <- read_gst("release_agemut.rds")$report
age_test <- function(report) {
  stopifnot(!anyDuplicated(report[key]),all(report$width==report$end-report$start+1L))
  age <- -report$Fold
  status <- ifelse(report$FDR<threshold & age>0,"up",
                   ifelse(report$FDR<threshold & age<0,"down","below_threshold"))
  data.frame(chr=report$seqnames,start=report$start,end=report$end,source_row=seq_len(nrow(report)),
     age,status,FDR=report$FDR,conc_difference=report$Conc_adult-report$Conc_young)
}

# 1. The report coefficient is young relative to adult. Check the
# sign against the group concentrations. A shrunken estimate can
# differ from a direct subtraction, especially near zero.
control <- age_test(ctrl)
mutant <- age_test(mut)
reports <- list(control=control,mutant=mutant)
counts <- do.call(rbind,lapply(names(reports),function(genotype) {
  x <- reports[[genotype]]
  n <- table(x$status)
  data.frame(genotype,status=names(n),n_peak=as.integer(n),N_tested=nrow(x),
             fraction=as.numeric(n)/nrow(x))
}))
orientation <- do.call(rbind,lapply(names(reports),function(genotype) {
  x <- reports[[genotype]]
  data.frame(genotype,n=nrow(x),sign_agreement=mean(sign(x$age)==sign(x$conc_difference)))
}))
print(counts)
print(orientation)
write_precise(counts,file.path(gene_out,"age_count_denominators.tsv"))
write_precise(orientation,file.path(gene_out,"age_orientation.tsv"))

# 2. Full coordinate agreement is rare after independent centering.
# Keep the order of control tests and show the joint calls without
# first asking for a gain in either genotype.
id <- function(d) paste(d$chr,d$start,d$end,sep=":")
m <- match(id(control),id(mutant))
a <- control[!is.na(m),]
b <- mutant[m[!is.na(m)],]
stopifnot(identical(id(a),id(b)),!anyDuplicated(b$source_row))
common <- data.frame(a[c("chr","start","end")],c_age=a$age,status_ctrl=a$status,FDR_ctrl=a$FDR,
                     m_age=b$age,status_mut=b$status,FDR_mut=b$FDR,
                     ctrl_row=a$source_row,mut_row=b$source_row)
joint <- with(common,table(status_ctrl,status_mut))
print(joint)
write_precise(common,file.path(gene_out,"age_exact_common.tsv.gz"))
write_precise(data.frame(status_ctrl=rownames(joint),as.data.frame.matrix(joint)),
              file.path(gene_out,"age_status_exact_joint.tsv"))

# 3. Recover the original conditional comparison. A control peak with
# a gain keeps the earliest overlapping mutant gain in report order.
# Record every candidate. A mutant can partner several controls.
c_up <- subset(control,status=="up")
m_up <- subset(mutant,status=="up")
ranges <- function(x) GRanges(x$chr,IRanges(x$start,x$end))
hits <- findOverlaps(ranges(c_up),ranges(m_up),ignore.strand=TRUE)
x <- queryHits(hits)
y <- subjectHits(hits)
all <- data.frame(ctrl_row=c_up$source_row[x],mut_row=m_up$source_row[y],
         n_mut_overlaps=tabulate(x,nrow(c_up))[x],
         overlap_bp=pmin(c_up$end[x],m_up$end[y])-pmax(c_up$start[x],m_up$start[y])+1L)
all <- all[order(all$ctrl_row,all$mut_row),]
all$chosen <- !duplicated(all$ctrl_row)
used <- subset(all,chosen)
left <- control[used$ctrl_row,]
right <- mutant[used$mut_row,]
pairs <- data.frame(c_chr=left$chr,c_start=left$start,c_end=left$end,
               m_chr=right$chr,m_start=right$start,m_end=right$end,c_age=left$age,m_age=right$age,used)
# The archived pair file grouped control chromosomes in first-seen order.
pairs <- pairs[order(match(pairs$c_chr,unique(c_up$chr)),pairs$ctrl_row),]
print(head(subset(pairs,n_mut_overlaps>1L)))
cat(nrow(pairs),"selected pairs,",length(unique(pairs$mut_row)),"unique mutants,",
    sum(pairs$c_start==pairs$m_start & pairs$c_end==pairs$m_end),"exact matches\n")
write_precise(all,file.path(gene_out,"age_all_partners.tsv.gz"))
write_precise(pairs,file.path(gene_out,"age_legacy_overlap_pairs.tsv.gz"))

# 4. Subtraction on the log2 scale gives a log2 ratio. Dividing two
# medians already in log2 units was the earlier descriptive shortcut.
summarize_pairs <- function(d,label) {
  change <- d$m_age-d$c_age
  data.frame(population=label,n_pairs=nrow(d),median_ctrl_log2_age_fold=median(d$c_age),
      median_mut_log2_age_fold=median(d$m_age),median_paired_log2_difference=median(change),
      mean_paired_log2_difference=mean(change),mut_more_positive=sum(change>0),
      ctrl_more_positive=sum(change<0),equal=sum(change==0),
      median_paired_fold_ratio_linear=2^median(change),
      ratio_of_median_log2_values=if(median(d$c_age)!=0) median(d$m_age)/median(d$c_age) else NA_real_)
}
c_gain <- common$status_ctrl=="up"
m_gain <- common$status_mut=="up"
summary <- rbind(summarize_pairs(common,"all_exact_common"),
    summarize_pairs(common[c_gain & m_gain,],"exact_both_up"),
    summarize_pairs(common[c_gain | m_gain,],"exact_either_up"),
    summarize_pairs(common[c_gain & !m_gain,],"exact_ctrl_up_only"),
    summarize_pairs(common[!c_gain & m_gain,],"exact_mut_up_only"),
    summarize_pairs(common[!c_gain & !m_gain,],"exact_neither_up"),
    summarize_pairs(pairs,"legacy_overlap_both_up"))
print(summary)
write_precise(summary,file.path(gene_out,"age_paired_fold_sensitivity.tsv"))
cat("Saved common coordinates, every gain pair and seven age contrasts in",gene_out,"\n")
