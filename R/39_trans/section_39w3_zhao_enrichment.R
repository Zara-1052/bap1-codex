# 39_trans/section_39w3_zhao_enrichment.R
# How much apparent enhancer self-association is explained by the number of available contacts?
# Unit  one directed pair of panels in one mouse library, mask and counting scale
# Inputs  39w1 window fractions and 39w2 per-chromosome totals
# Outputs  39_trans/tables/zhao/{library_quantities,library_values,
#          chromosome_terms,sex_check}.tsv[.gz] and the ten-digit model inputs
# Working directory  research/R. Rscript 39_trans/section_39w3_zhao_enrichment.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "39_trans/tables/zhao"
design <- readRDS(file.path(out,"design.rds"))
bins <- design$bins
samples <- design$samples
scales <- c("raw","bal")
first <- readRDS(file.path(out,"pixels/adult_ctrl_M1.rds"))
pairs <- first$pairs
autosomes <- paste0("chr",1:19)

# 39w3.1  Reconstruct one ordered chromosome-pair table
# Each row of R has one marginal contact total for each partner
# chromosome. The conditioned null preserves each of those totals.
# The uniform null permits every position in a chromosome to act alike.
chromosome_terms <- function(sample,mask,kind,panel_index) {
    eligible <- sample$keep[[mask]]
    i <- match(kind,scales)
    j <- panel_index
    R <- matrix(sample$R[[mask]][,i],ncol=19L)[eligible,,drop=FALSE]
    obs <- matrix(sample$O[[mask]][,j+(i-1L)*nrow(pairs)],ncol=19L)
    code <- bins$chromosome[eligible]
    f <- design$fraction[eligible,pairs$source[j]]
    g <- design$fraction[eligible,pairs$target[j]]
    n <- tabulate(code,19L)
    T <- rowsum(R,code)
    F <- rowsum(f*R,code)
    G <- rowsum(g*R,code)
    nf <- rowsum(f,code)[,1L]
    ng <- rowsum(g,code)[,1L]
    conditional <- F*t(G)/T
    uniform <- T*outer(nf,ng)/outer(n,n)
    diag(conditional) <- 0
    diag(uniform) <- 0
    stopifnot(!anyNA(conditional),all(n>0L),all(diag(obs)==0))
    list(T=T,F=F,G=G,O=obs,M=conditional,U=uniform)
}
example <- chromosome_terms(first,"merged","raw",1L)
print(data.table(partner=autosomes,contacts=example$T[1,],observed=example$O[1,],
                 uniform=example$U[1,],conditional=example$M[1,]))
cat("Adult control M1, enhancer preference",sum(example$O)/sum(example$M),"\n")

# 39w3.2  Contrast the conditioned and global partner distributions
# Omit a chromosome on both axes. For the global benchmark recompute
# the remaining trans total of each participating chromosome. No count
# can be paired with a genomic bin on its own chromosome.
summarize <- function(x,omit="none") {
    good <- autosomes!=omit
    keep <- outer(good,good,"&")
    diag(keep) <- FALSE
    first <- rowSums(x$F*keep)
    second <- rowSums(x$G*keep)
    S <- sum(x$T[keep])
    global <- (sum(first)*sum(second)-sum(first*second))/S
    data.table(omit,O=sum(x$O[keep]),M=sum(x$M[keep]),U=sum(x$U[keep]),G=global,
       T_sym_maxrel=max(abs(x$T-t(x$T))[keep]/x$T[keep]))
}
all_panels <- list()
details <- list()
quality <- list()
sex <- list()
for (id in samples$library) {
    x <- readRDS(file.path(out,"pixels",paste0(id,".rds")))
    stopifnot(identical(x$id,id))
    for (mask in names(x$keep)) for (kind in scales) for (j in seq_len(nrow(pairs))) {
        panel <- pairs$panel[j]
        terms <- chromosome_terms(x,mask,kind,j)
        omit <- if (mask=="merged" && panel=="enhxenh") c("none",autosomes) else "none"
        estimate <- rbindlist(lapply(omit,function(z) summarize(terms,z)))
        estimate[omit=="none",valid_trans := sum(terms$T)/2]
        estimate[omit=="none",total := unname(x$quality["total"])]
        if (j==1L) {
            check <- sum(design$fraction[,"enh"]*matrix(x$Pe[,match(kind,scales)],ncol=19))
            if (mask=="merged") stopifnot(abs(check-sum(terms$O))<1e-9*sum(terms$O))
        }
        key <- data.table(library=id,mask,kind,panel)
        all_panels[[length(all_panels)+1L]] <- cbind(key,estimate)
        details[[length(details)+1L]] <- cbind(key,data.table(
          first=rep(autosomes,19L),second=rep(autosomes,each=19L),
          total=as.vector(terms$T),left=as.vector(terms$F),right=as.vector(t(terms$G)),
          observed=as.vector(terms$O),conditional=as.vector(terms$M),uniform=as.vector(terms$U)))
    }
    # 39w3.3  Sex and trans fraction are coverage diagnostics
    # The audit counted contacts entirely within X, 19 or Y. The later
    # check used bin-level total coverage and all contacts touching Y.
    q <- as.list(x$quality)
    usable <- bins$full & x$coverage>0
    chrX <- x$coverage[usable & bins$chrom=="chrX"]
    chr19 <- x$coverage[usable & bins$chrom=="chr19"]
    auto <- x$coverage[usable & bins$autosome]
    mean_cis <- function(chr) unname(x$cis[chr])/sum(bins$chrom==chr)
    sex[[id]] <- data.table(library=id,X_per_bin_over_chr19_per_bin=mean_cis("chrX")/mean_cis("chr19"),
              chrY_cis_contacts=unname(x$cis["chrY"]),chrY_cis_per_million=1e6*unname(x$cis["chrY"])/q$total)
    quality[[id]] <- cbind(data.table(library=id),as.data.table(q),
       data.table(chrY_per_million=1e6*q$y_touch/q$total,
         tf_all_autosomal=q$trans_auto/(q$trans_auto+q$cis_auto),
         tf_masked=q$raw_vtrans/(q$raw_vtrans+q$raw_vcis),tf_masked_over_total=q$raw_vtrans/q$total,
         X_over_chr19_median=median(chrX)/median(chr19),X_over_autosome_median=median(chrX)/median(auto),
         X_over_autosome_median_trimmed=median(chrX[chrX>median(auto)/5])/median(auto)))
}
values <- rbindlist(all_panels)
values[,preference := O/M]
values[,uniform := O/U]
values[,supply := M/U]
values[,global := O/G]
stopifnot(max(abs(values$preference*values$supply-values$uniform))<1e-11)
print(values[panel=="enhxenh" & kind=="bal" & mask=="merged" & omit=="none",
             .(library,preference,supply,uniform,global,valid_trans)])
write_precise(values,file.path(out,"library_quantities.tsv"))
write_precise(rbindlist(details),file.path(out,"chromosome_terms.tsv.gz"))
write_precise(rbindlist(sex),file.path(out,"sex_check.tsv"))

# 39w3.4  Link the two age comparisons by unique library ID
# Only the twelve original mice enter the inferential comparison. The
# two additional adult controls check sensitivity to sequencing depth.
summary <- rbindlist(quality)[library %in% samples[primary==TRUE,library]]
summary[,age := sub("_.*","",library)]
summary[,genotype := sub("_M.*","",sub("^[^_]+_","",library))]
for (key in c(enh="enhxenh",gene="genexgene",cross="enhxgene")) {
    short <- c(enhxenh="enh",genexgene="gene",enhxgene="cross")[[key]]
    for (scale in scales) {
        selected <- values[mask=="merged" & omit=="none" & panel==key & kind==scale]
        idx <- match(summary$library,selected$library)
        stopifnot(!anyNA(idx),!anyDuplicated(selected$library))
        fields <- paste(scale,short,c("O","M","U","pref","uniform"),sep="_")
        summary[,(fields) := selected[idx,.(O,M,U,preference,uniform)]]
    }
}
print(summary[,.(library,tf_masked_over_total,tf_all_autosomal,chrY_per_million,X_over_autosome_median)])
write_precise(summary,file.path(out,"library_values.tsv"))
# The later regressions read the frozen ten-significant-digit transfer.
write_precise(summary,file.path(out,"library_values_10g.tsv"),digits=10L)
write_precise(values,file.path(out,"library_quantities_10g.tsv"),digits=10L)
cat("Saved the complete ordered comparisons and support in",out,"\n")
