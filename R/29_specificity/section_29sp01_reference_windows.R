# 29_specificity/section_29sp01_reference_windows.R
# Where should a gene-body mark be visible despite low H3K27me3?
# Unit    a 20–200 kb gene, one oriented segment or a historical H3K27me3 comparison window
# Inputs  03 M25 genes, 29c04 masks, 11 workbook rows, 10 TE-aware RNA, 34 regional RNA and 29a2 windows
# Outputs 29_specificity/tables/ candidate_genes, measurement_windows, expression_groups and RNA coverage sensitivity
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp01_reference_windows.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
out <- specific_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genes <- fread("03_regions/tables/all_genes.tsv.gz")
masks <- readRDS("29_coding/tables/masks.rds")
files <- anchor_paths()
book <- fread("11_workbooks/tables/adult_genes.tsv",na.strings=c("","NA"))
te <- fread("10_rna/tables/adult_te_age_sex_adjusted_genes.tsv",na.strings=c("","NA"))
prior <- fread("29_polycomb/tables/legacy/late_reference.tsv.gz")
rna <- fread("34_regional/tables/rna_bin_counts.tsv.gz")
channels <- grep("^RNAseqLate",names(rna),value=TRUE)

# 29sp01.1  Require an isolated coding gene and ten clean flanking kb ----
# Isolated from other coding genes and isolated from all genes
# are distinct flags. The expression diagnostic uses both.
candidates <- genes[gene_type=="protein_coding" & ambiguous_symbol==FALSE & between(end-start,20000L,200000L)]
wide <- candidates[,.(chrom,start=start-10000L,end=end+10000L)]
candidates[,clear:=overlap_flags(wide,masks)$clean]
candidates[,alone:=touching(wide,genes)==1L]
candidates[,single_coding:=touching(wide,genes[gene_type=="protein_coding"])==1L]
print(candidates[,.N,by=.(clear,single_coding,alone)])
keep <- candidates[clear & single_coding]
g <- keep[,.(chrom,start,end,gene_id,name,strand,gene_type,tss,ensembl,center,
            ambiguous_symbol,in_evoC,evoC_end,alone,single_coding)]
write_precise(candidates,file.path(out,"candidate_genes.tsv.gz"))

# 29sp01.2  Preserve workbook ambiguity and absent expression records ----
# The earlier workbook uses symbols. The independent RNA fit
# uses unversioned Ensembl keys. A missing value alone is not
# evidence for silence.
duplicates <- book[,.(copies=.N),by=gene_symbol][copies>1L]
unique_book <- book[!gene_symbol %in% duplicates$gene_symbol]
w <- match(g$name,unique_book$gene_symbol)
t <- match(g$ensembl,te$gene_id_unversioned)
stopifnot(!anyDuplicated(te$gene_id_unversioned))
g[,c("wb_ctrl","wb_mut","wb_lfc"):=list(unique_book$mean_denominator[w],
            unique_book$mean_numerator[w],unique_book$log2FoldChange[w])]
g[,c("te_base","te_lfc"):=list(te$baseMean[t],te$log2FoldChange[t])]
g[,landmark:=paste0("gene_",ensembl)]
g <- regional_counts(g)
print(g[is.na(wb_ctrl),.(genes=.N,also_no_TE=sum(is.na(te_base)),zero_bin=sum(n_read_max==0))])
write_precise(duplicates,file.path(out,"duplicate_symbols.tsv"))
write_precise(g[is.na(wb_ctrl) | is.na(te_base)],file.path(out,"missing_expression.tsv.gz"))

# The historical summary samples three 25 kb bins per gene at
# most. Check how often inspecting every intersecting bin changes
# the quiet classification, without changing the original panel.
rna[,depth:=rowSums(.SD),.SDcols=channels]
all_bins <- matches(g,rna[,.(chrom,start,end=start+25000L)])
all_bins[,depth:=rna$depth[j]]
maximum <- all_bins[,.(covered=.N,all_max=max(depth)),by=i]
stopifnot(setequal(maximum$i,seq_len(nrow(g))))
check <- cbind(g[,.(landmark,chrom,start,end,n_read_max,wb_ctrl,te_base)],maximum[order(i),!"i"])
check[,original_quiet:=is.na(wb_ctrl) & is.na(te_base) & n_read_max==0]
check[,all_quiet:=is.na(wb_ctrl) & is.na(te_base) & all_max==0]
print(check[,.(max_changed=sum(n_read_max!=all_max),classification_changed=sum(original_quiet!=all_quiet))])
write_precise(check,file.path(out,"all_bin_sensitivity.tsv.gz"))

# 29sp01.3  Follow the gene in transcriptional order ----
# The body partitions divide [start,end) without gaps even
# when the length is not divisible by ten. Four landmarks
# instead use an inclusive central base with 2 kb on either side.
windows <- list()
for (j in 0:9) {
  rank <- ifelse(g$strand=="+",j,9L-j)
  bp <- g$end-g$start
  z <- copy(g)
  z[,start:=g$start+(bp*rank)%/%10L]
  z[,end:=g$start+(bp*(rank+1L))%/%10L]
  z[,part:=paste0("body",j+1L)]
  windows[[length(windows)+1L]] <- z
}
offsets <- c(upstream=-6000L,TSS=0L,end_site=0L,downstream=6000L)
for (label in names(offsets)) {
  z <- copy(g)
  first <- label %in% c("upstream","TSS")
  pivot <- ifelse((g$strand=="+")==first,g$start,g$end-1L)
  position <- pivot+ifelse(g$strand=="+",1L,-1L)*offsets[label]
  z[,c("start","end","part"):=list(position-2000L,position+2001L,label)]
  windows[[length(windows)+1L]] <- z
}
body <- rbindlist(windows)
body[,center:=(start+end-1L)%/%2L]
body[,region:="gene"]
print(body[landmark==g$landmark[1],.(name,strand,start,end,part)])
lengths <- body[startsWith(part,"body"),.(bases=sum(end-start)),by=landmark]
stopifnot(all(lengths$bases==g$end-g$start))
groups <- gene_groups(body)
write_precise(rbindlist(lapply(groups,function(x)data.table(landmark=x)),idcol="cohort"),
              file.path(out,"expression_groups.tsv.gz"))

# 29sp01.4  Preserve the independently called historical me3 reference ----
middle <- centered_region(prior,2000L)
refs <- cbind(middle,prior[,.(center,also_P60,active_reference,held)])
refs[,c("landmark","region","part"):=list(paste0("reference_",.I-1L),"reference","center")]
refs[,alone:=touching(refs,genes)==0L]
refs[,single_coding:=touching(refs,genes[gene_type=="protein_coding"])==0L]
for (name in c("normal_ac","epi_ac","epi_ac_mut","P12_ac"))
    refs[,(name):=touching(refs,read_intervals(files[name]))>0L]
refs <- regional_counts(refs)
print(vapply(quiet_groups(refs),sum,0))
regions <- rbind(body,refs,fill=TRUE)
stopifnot(!anyDuplicated(regions,by=c("landmark","part")),all(overlap_flags(regions,masks)$clean))
write_precise(regions,file.path(out,"measurement_windows.tsv.gz"))
cat("Saved",nrow(regions),"gene segments and historical H3K27me3 regions in",out,"\n")
