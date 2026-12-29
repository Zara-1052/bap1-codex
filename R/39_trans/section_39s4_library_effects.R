# 39_trans/section_39s4_library_effects.R
# How strong is the change across animals, given the small sample size?
# Unit  a raw 100 kb library or a pooled-count selection across six libraries
# Inputs  39s3 per-library measurements, 39p3 raw counts by separation
# Outputs  39_trans/tables/{replicate_qc.tsv,per_animal.tsv,library_effects.tsv,
#          genotype_allocations.tsv,selected_pixel_depth.tsv}
# Working directory  research/R. Rscript 39_trans/section_39s4_library_effects.R

source("39_trans/maps.R")
files <- fread("33_compartments/tables/trans_sources.tsv")[grepl("_M[123]$",id)]
thresholds <- c(10L,15L,20L)
folder <- file.path(out,"library_counts")
qc <- values <- pixels <- list()

# 39s4.1  Separate total depth, autosomal proportions and cis distance -----
# The trans fraction excludes sex and mitochondrial chromosomes from
# both numerator and denominator. The pooled files lack chrM entirely.
fractions <- function(age,sample,contacts,cis,trans,one,ten,same) {
    data.table(timepoint=age,library=sample,total_contacts=contacts,autosomal_cis=cis,autosomal_trans=trans,
       trans_fraction=trans/(cis+trans),cis_ge_1Mb_fraction_of_cis=one/cis,
       cis_ge_10Mb_fraction_of_cis=ten/cis,same_bin_fraction_of_cis=same/cis)
}
for (sample in files$id) {
    x <- readRDS(file.path(folder,paste0(sample,".rds")))
    d <- x$depth
    qc[[sample]] <- fractions(x$stage,x$library,d$total,d$cis,d$trans,d$far,d$distant,d$central)
    if (x$stage!="adult") next
    # Require a valid library-specific ICE ratio at each selected pair.
    for (t in thresholds) {
        chosen <- x$pixels[pooled>=t & is.finite(oe)]
        values[[length(values)+1L]] <- data.table(lib=x$library,geno=sub("_.*","",x$library),
            pooled_min=t,n=nrow(chosen),trans_raw=d$trans,raw_share_per_M=sum(chosen$count)/d$trans*1e6,
            mean_OE=mean(chosen$oe))
    }
    pixels[[sample]] <- x$pixels[pooled>=min(thresholds),.(i,j,count)]
}
depth <- fread(file.path(out,"raw_depth.tsv"))
for (name in samples$id) {
    x <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    d <- x$distances[version=="raw"]
    r <- depth[id==name]
    stopifnot(all(d$distance%%100000L==0L))
    qc[[name]] <- fractions(r$age,paste0(r$group,"_merged"),r$total,r$intra_sum,r$inter_sum,
          d[distance>=1000000L,sum(contacts)],d[distance>=10000000L,sum(contacts)],d[distance==0L,sum(contacts)])
}
quality <- rbindlist(qc)
print(quality[,.(timepoint,library,total_contacts,trans_fraction,cis_ge_1Mb_fraction_of_cis)])
write_precise(quality,file.path(out,"replicate_qc.tsv"))

# 39s4.2  How much does the selected count differ between builds? --------
all <- rbindlist(pixels,idcol="id")
all[, group := sub("_M[123]$","",id)]
reassembled <- dcast(all,i+j ~ group,value.var="count",fun.aggregate=sum)
pooled <- fread(file.path(out,"pooled_pixels.tsv.gz"))[valid==TRUE & pooled>=min(thresholds)]
matched <- merge(pooled[,.(i,j,c_ctrl,c_mut,pooled)],reassembled,by=c("i","j"),all=TRUE)
stopifnot(nrow(matched)==nrow(pooled),!anyNA(matched))
matched[, replicate_sum := adult_ctrl + adult_mut]
print(matched[,.(count_changes=sum(pooled!=replicate_sum),largest=max(abs(pooled-replicate_sum)))])
write_precise(matched,file.path(out,"selected_pixel_depth.tsv"))

# 39s4.3  Use the six adult animals as the allocation units --------------
# Compare means in fold units before taking a logarithm. Evaluate each
# possible group of three as a mutant assignment for the one-sided test.
by_library <- rbindlist(values)
assignments <- combn(6L,3L)
effects <- allocations <- list()
for (t in thresholds) {
    x <- by_library[pooled_min==t][order(lib)]
    stopifnot(nrow(x)==6L,all(table(x$geno)==3L))
    ctrl <- x[geno=="ctrl",mean_OE]
    mut <- x[geno=="mut",mean_OE]
    effect <- log2(mean(mut)/mean(ctrl))
    observed <- which(x$geno=="mut")
    draws <- apply(assignments,2,function(i) log2(mean(x$mean_OE[i])/mean(x$mean_OE[-i])))
    # A direction-free ratio keeps complementary allocations exactly
    # tied even when log2(a/b) and -log2(b/a) differ in their last bit.
    absolute <- apply(assignments,2,function(i) {
        means <- c(mean(x$mean_OE[i]),mean(x$mean_OE[-i]))
        max(means)/min(means)
    })
    labels <- apply(assignments,2,function(i) paste(x$lib[i],collapse=";"))
    allocations[[as.character(t)]] <- data.table(pooled_min=t,mutant_labels=labels,
                          log2_ratio=draws,observed=labels==paste(x$lib[observed],collapse=";"))
    effects[[as.character(t)]] <- data.table(pooled_min=t,controls=mean(ctrl),mutants=mean(mut),
         log2_ratio=effect,n_lower=sum(outer(mut,ctrl,"<")),one_sided=mean(draws<=effect),
         two_sided=mean(absolute>=max(mean(mut),mean(ctrl))/min(mean(mut),mean(ctrl))))
}
print(by_library)
print(rbindlist(effects))
write_precise(by_library,file.path(out,"per_animal.tsv"))
write_precise(rbindlist(allocations),file.path(out,"genotype_allocations.tsv"))
write_precise(rbindlist(effects),file.path(out,"library_effects.tsv"))
cat("Saved individual contact composition and all 20 allocations in",out,"\n")
