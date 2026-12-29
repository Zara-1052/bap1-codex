# 38_gene_contacts/section_38u2b_same_cpg_effects.R
# Does total modified CG change more at the high-acetylation CpGs?
# Unit  a shared CpG on both platforms, then one high-minus-low mean per gene
# Inputs  38u2a strands, 38j3 selected sites, 38f1–2 reference exposures
# Outputs  tables/synthesis/assay_{ranks.tsv.gz,pairs.rds,genes.tsv.gz,
#          contrasts.tsv,precision.tsv}
# Working directory  research/R
# Rscript 38_gene_contacts/section_38u2b_same_cpg_effects.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("38_gene_contacts/scale_models.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
out <- file.path(input,"synthesis")
site <- readRDS(file.path(input,"chemistry_sites.rds"))
counts <- readRDS(file.path(out,"paired_strands.rds"))
bins <- readRDS(file.path(input,"scale_input.rds"))
second <- readRDS(file.path(input,"secondary.rds"))
keys <- c("chrom","start","gene")
positions <- bins[, .(chrom,start,gene,ac20)]
rankings <- c("ac20","P21ratio")
pool_names <- paste0(rep(c("ctrl_", "mut_"), each = 4L), c("F1","F2","M1","M2"))
fields <- paste0("T",8:15)

# 38u2b.1  Reconstruct the rankings without using the exported tail labels --
# One ranking is normal P20 acetylation. The other uses P21 IP and input.
# Average over all measured bins before assigning the top fifth of genes.
stopifnot(identical(positions[, ..keys],second[, ..keys]))
positions[, P21ratio := log2((second$P21_IP + .01)/(second$P21_input + .01))]
for (label in rankings) {
    ordered <- positions[order(gene,get(label),start)]
    means <- ordered[, .(score=mean(get(label))), by=gene][order(score,gene)]
    highest <- tail(means$gene,nrow(means) %/% 5L)
    ordered[, rank := seq_len(.N), by=gene]
    ordered[, side := fcase(rank <= .N %/% 5L, -1L,
                            rank > .N - .N %/% 5L, 1L, default=0L), by=gene]
    i <- ordered[positions,on=keys,which=TRUE]
    stopifnot(!anyNA(i), !anyDuplicated(i))
    set(positions,j=paste0(label,"_tail"),value=ordered$side[i])
    set(positions,j=paste0(label,"_top"),value=positions$gene %in% highest)
}
j <- positions[site,on=keys,which=TRUE]
stopifnot(!anyNA(j))
assignment <- positions[j]
assignment[, row := .I]
assignment[, pos := site$pos]
print(assignment[, .N, by=.(ac20_tail,P21ratio_tail)])
write_precise(positions,file.path(out,"assay_ranks.tsv.gz"))

# 38u2b.2  Compare the same eight pools at EM-covered sites -----------------
# Average the two strand percentages within each EM library. A site must
# have depth in both strands in every control and mutant pool. The evoC
# assay pools counts over the two strands before forming the percentage.
deep <- counts$deep
depth <- rate <- matrix(NA_real_,nrow(deep),8L,dimnames=list(NULL,pool_names))
for (id in pool_names) {
    a <- deep[[paste0(id,"_p_n")]]
    b <- deep[[paste0(id,"_m_n")]]
    depth[,id] <- pmin(a,b)
    plus <- deep[[paste0(id,"_p_mod")]] / pmax(1,a)
    minus <- deep[[paste0(id,"_m_mod")]] / pmax(1,b)
    rate[,id] <- 100 * (plus + minus) / 2
}
minimum <- apply(depth,1,min)
delta <- function(z) rowMeans(z[,5:8]) - rowMeans(z[,1:4])
em <- delta(rate)
evoc <- as.matrix(site[, ..fields])
retained <- delta(evoc[deep$row,])
precise <- delta(as.matrix(deep[, ..fields]))
print(deep[which(deep$background & minimum >= 1L)[1],.(chrom,pos,row)])
cat(nrow(deep),"matched sites,",sum(minimum>=1L),"covered on every EM strand\n")

# 38u2b.3  Average over sites within each arm, then weight genes equally ----
# The denominator is genes with observations on both sides. Record the
# sites with no opposite arm before filtering. Genomic uncertainty omits
# each of the 19 chromosomes in turn. The top-minus-rest difference uses
# both panels' estimates after removing the same chromosome.
paired_estimates <- function(rows, values, ranking, comparison) {
    d <- assignment[rows,.(row,gene,chrom)]
    d[, side := assignment[[paste0(ranking,"_tail")]][rows]]
    d[, top := assignment[[paste0(ranking,"_top")]][rows]]
    fields <- colnames(values)
    stopifnot(all(is.finite(values)),nrow(d)==nrow(values))
    d <- cbind(d,as.data.table(values))
    arms <- d[side!=0L, c(list(sites=.N),lapply(.SD,mean)), by=.(gene,chrom,top,side),.SDcols=fields]
    paired <- arms[,.(both=.N==2L),by=gene][both==TRUE,gene]
    selected <- d[side!=0L & gene %in% paired,.(row,side,top)]
    high <- arms[side>0L & gene %in% paired][order(gene)]
    low <- arms[side<0L & gene %in% paired][order(gene)]
    stopifnot(identical(high$gene,low$gene),identical(high$top,low$top))
    genes <- high[,.(gene,chrom,top,high_sites=sites)]
    genes[, low_sites:=low$sites]
    genes[, (fields) := as.data.table(as.matrix(high[,fields,with=FALSE])-as.matrix(low[,fields,with=FALSE]))]
    genes[, ranking:=ranking]
    genes[, comparison:=comparison]
    estimate <- function(choose) {
        x <- genes[choose]
        stopifnot(nrow(x)>=30L,uniqueN(x$chrom)==19L)
        z <- as.matrix(x[, ..fields])
        means <- vapply(0:19,function(k) colMeans(z[x$chrom!=paste0("chr",k),,drop=FALSE]),numeric(length(fields)))
        colnames(means) <- paste0("omit",0:19)
        means
    }
    top <- estimate(genes$top)
    rest <- estimate(!genes$top)
    collect <- function(values, name, keep=NULL) {
        interval <- t(apply(values,1,genomic_interval))
        support <- data.table(genes=NA_integer_,high_sites=NA_integer_,low_sites=NA_integer_)
        if (!is.null(keep)) support <- genes[keep,.(genes=.N,high_sites=sum(high_sites),low_sites=sum(low_sites))]
        cbind(data.table(comparison,ranking,group=name,measure=fields,
              gap=interval[,1],lo=interval[,2],hi=interval[,3]),support,as.data.table(values))
    }
    results <- rbind(collect(top,"top",genes$top),collect(rest,"rest",!genes$top),
                     collect(top-rest,"top_minus_rest"))
    list(results=results,genes=genes,sites=selected,unpaired=d[side!=0L & !gene %in% paired,row])
}
reports <- memberships <- gene_effects <- list()
for (panel in c("random","developmental")) for (min_depth in c(1L,3L)) {
    name <- paste0(panel,min_depth)
    use <- minimum >= min_depth & (if (panel=="random") deep$background else deep$tail)
    # Preserve the released single-precision values and quantify the effect
    # of recomputing from the independently decoded integer strand sums.
    y <- cbind(EM=em, evoC=retained, EM_minus_evoC=em-retained, integer_evoC=precise,
               rounding=precise-retained)
    for (ranking in rankings) {
        result <- paired_estimates(deep$row[use],y[use,],ranking,name)
        key <- paste(name,ranking)
        reports[[key]] <- result$results
        memberships[[key]] <- result[c("sites","unpaired")]
        gene_effects[[key]] <- result$genes
    }
}
print(reports[["random1 ac20"]][group=="top",.(measure,genes,high_sites,low_sites,gap,lo,hi)])

# 38u2b.4  Compare four pilot choices with the same evoC positions ----------
# Require at least one read in the combined dyad for each pair member.
# The female-only evoC estimate avoids the overlap with the male pilots.
pilot <- counts$pilot
pilot_percent <- function(id) {
    total <- pilot[,paste0("W_",id,"_p_n")] + pilot[,paste0("W_",id,"_m_n")]
    modified <- pilot[,paste0("W_",id,"_p_mod")] + pilot[,paste0("W_",id,"_m_mod")]
    total[total==0L] <- NA
    100 * modified / total
}
pairs <- list(matched_1=c("ctrl_3139","mut_3391"),matched_2=c("ctrl_3200","mut_3201"),
              cross_1=c("ctrl_3139","mut_3201"),cross_2=c("ctrl_3200","mut_3391"))
differences <- evoc[,5:8] - evoc[,1:4]
for (name in names(pairs)) {
    ids <- pairs[[name]]
    change <- pilot_percent(ids[2]) - pilot_percent(ids[1])
    rows <- which(is.finite(change))
    y <- cbind(WGBS=change,evoC=rowMeans(differences),evoC_female=rowMeans(differences[,1:2]))
    for (ranking in rankings) {
        result <- paired_estimates(rows,y[rows,],ranking,name)
        key <- paste(name,ranking)
        reports[[key]] <- result$results
        memberships[[key]] <- result[c("sites","unpaired")]
        gene_effects[[key]] <- result$genes
    }
    cat(name,length(rows),"shared CpGs\n")
}
combined <- rbindlist(reports)
answers <- combined[!measure %in% c("integer_evoC","rounding")]
precision <- combined[measure %in% c("integer_evoC","rounding")]
stopifnot(nrow(answers)==144L, !anyDuplicated(answers,by=c("comparison","ranking","group","measure")))
print(answers[group=="top" & ranking=="ac20" & measure %in% c("EM","WGBS"),.(comparison,genes,gap,lo,hi)])
write_precise(answers,file.path(out,"assay_contrasts.tsv"))
write_precise(precision,file.path(out,"assay_precision.tsv"))
write_precise(rbindlist(gene_effects,use.names=TRUE,fill=TRUE),file.path(out,"assay_genes.tsv.gz"))
saveRDS(memberships,file.path(out,"assay_pairs.rds"))
cat("Saved all gene means, matched sites and chromosome omissions in",out,"\n")
