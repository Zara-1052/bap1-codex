# 92_provenance/section_92k_index_and_route.R
# Can read provenance or missing reference sequence account for the adult contrasts?
# Unit  one adult H2AK119ub library, then a matched date or same-genotype pair
# Inputs  20a download routes, 22d class totals, 22j paired mapping counts
# Outputs  92_provenance/tables/routes/{mask_genotype,mask_pairs,shares,route_check}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92k_index_and_route.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/routes"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
variants <- fread(file.path(root,"sensitivity/variant_counts.tsv.gz"))
public <- fread("20_fragments/tables/realignments.tsv",colClasses=list(character="collection"))[
    assay=="H2AK119ub",.(srr=run,public_name=sample,date=collection,genotype=gt,route)]
counts <- fread(file.path(root,"class_counts.tsv"),colClasses=list(character="date"))[stage=="adult" & mark=="ub"]
stopifnot(!anyDuplicated(public$srr),setequal(public$public_name,counts$name))

# 92k.1  Do the genotypes lose different fractions on the laboratory mask?
# The fullx code records both 50 bp labels. Divide by eight to retrieve
# the lab label on either alignment. Count all lab-unreadable midpoints,
# including ones that remain unreadable on the full genome.
both <- variants[scheme=="fullx" & variant=="q30_dedup"]
both[,`:=`(lab_class=code%/%8L,full_class=code%%8L)]
by_sample <- both[,.(n_unique_q30=sum(count),n_in_lab_unreadable=sum(count[lab_class==7L]),
               n_unreadable_both=sum(count[lab_class==7L & full_class==7L])),by=.(srr,mapping)]
by_sample[,reference:=ifelse(mapping=="full","full_mm10","lab_index")]
observed <- merge(by_sample,public,by="srr",all=TRUE)
observed[,frac_in_lab_unreadable:=n_in_lab_unreadable/n_unique_q30]
print(observed[,.(n=.N,min=min(frac_in_lab_unreadable),max=max(frac_in_lab_unreadable)),by=reference])
full <- observed[reference=="full_mm10"]
excluded <- public[!full,on="srr"]
print(excluded)
paired <- full[,.(frac_unreadable_ctrl=mean(frac_in_lab_unreadable[genotype=="ctrl"]),
                 frac_unreadable_mut=mean(frac_in_lab_unreadable[genotype=="mut"])),by=date]
paired <- paired[is.finite(frac_unreadable_ctrl) & is.finite(frac_unreadable_mut)]
paired[,log2_mut_ctrl_readable_share:=log2(1-frac_unreadable_mut)-log2(1-frac_unreadable_ctrl)]
paired[,log2_mut_ctrl_unreadable_share:=log2(frac_unreadable_mut)-log2(frac_unreadable_ctrl)]
print(paired)
cat("Mean readable log2 contrast",mean(paired$log2_mut_ctrl_readable_share),"\n")
write_precise(observed,file.path(out,"mask_genotype.tsv"))
write_precise(excluded,file.path(out,"no_remapping.tsv"))
write_precise(paired,file.path(out,"mask_pairs.tsv"))

# 92k.2  Contrast routes within genotype and date --------------------------
# There is one date and genotype with both routes. Other same-date
# replicate pairs show the range of differences without a route change.
# The fragment shares exclude the unreadable category from the denominator.
fields <- class_names[1:7]
raw <- as.matrix(counts[,paste0("n_",fields),with=FALSE])
stopifnot(all(rowSums(raw)==counts$readable_total))
shares <- raw/rowSums(raw)
colnames(shares) <- fields
metadata <- public[match(counts$srr,srr)]
table <- cbind(metadata,as.data.table(shares))
write_precise(table,file.path(out,"shares.tsv"))
pairs <- table[order(public_name),if (.N==2L) list(a=public_name[1],b=public_name[2],
               a_source=route[1],b_source=route[2]),by=.(date,genotype)]
tag <- function(x) ifelse(x=="normalized_sra","normalized",x)
pairs[,comparison:=sprintf("%s_vs_%s (%s, %s)",tag(a_source),tag(b_source),genotype,date)]
effects <- log2(shares[match(pairs$a,table$public_name),]/shares[match(pairs$b,table$public_name),])
result <- cbind(pairs,as.data.table(effects))
result[,max_abs:=apply(abs(effects),1L,max)]
print(result[,.(comparison,max_abs)])
write_precise(result,file.path(out,"route_check.tsv"))
cat("Saved sample and date comparisons under",out,"\n")
