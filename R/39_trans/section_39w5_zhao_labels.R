# 39_trans/section_39w5_zhao_labels.R
# Do local Bap1 coverage and the Cre insertion support the genotype labels?
# Unit  one 5 kb raw Hi-C bin within a mouse, before any merging
# Inputs  the twelve original 5 kb Coolers
# Outputs  39_trans/tables/zhao/{deletion_coverage,genotype_labels,cre_counts}.tsv
# Working directory  research/R. Rscript 39_trans/section_39w5_zhao_labels.R

source("39_trans/maps.R")
out <- "39_trans/tables/zhao"
libraries <- fread(file.path(out,"libraries.tsv"))[primary==TRUE]
deleted <- c(31253575L,31257288L)
region <- c(29250000L,33250000L)
step <- 5000L
cre_site <- c(49660000L,49835000L)
control_site <- c(45000000L,49000000L)

# 39w5.1  Sum the local cis submatrix counting a diagonal only once
# The reference is the median of nonzero bins whose centers are strictly
# between 50 and 500 kb from the beginning of the missing interval.
score <- function(id) {
    fields <- strsplit(id,"_",fixed=TRUE)[[1]]
    label <- paste(fields[2:3],collapse="_")
    file <- if (fields[1]=="P13") file.path(hic_root,"P13/reps",paste0(label,"_merged.5000.cool")) else
                                    file.path(hic_root,"adult_reps",paste0(label,".5000.raw.cool"))
    h <- open_cooler(file)
    on.exit(h$close())
    index <- cooler_index(h,step)
    offset <- function(chr) index$offsets[match(chr,index$chromosomes)]
    left <- offset("chr14")+region[1]%/%step
    right <- offset("chr14")+region[2]%/%step
    z <- read_pixels(h,index,left,right)
    within <- z$b<right
    other <- within & z$a!=z$b
    cov <- weighted_counts(z$a[within]-left+1L,z$n[within],right-left)+
           weighted_counts(z$b[other]-left+1L,z$n[other],right-left)
    d <- data.table(library=id,start=seq(region[1],region[2]-step,by=step),coverage=cov)
    d[,distance := abs(start+step/2-deleted[1])]
    d[,overlap := pmax(0L,pmin(start+step,deleted[2])-pmax(start,deleted[1]))]
    d[,background := distance>50000 & distance<500000 & coverage>0]
    med <- median(d[background==TRUE,coverage])
    d[,ratio := coverage/med]
    hit <- d[overlap>0,ratio]
    stopifnot(length(hit)==2L)

    # 39w5.2  Check a second locus before interpreting a local decrease
    # The trans locus on chromosome 8 marks the insertion. Each local
    # 5 kb background bin includes both chromosome 6 partners.
    x <- offset("chr6")+c(64725000L,64735000L)%/%step
    y <- offset("chr8")
    if (y>x[1]) {
        p <- read_pixels(h,index,x[1],x[2])
        pos <- (p$b-y)*step
        counts <- p$n
    } else {
        p <- read_pixels(h,index,y+control_site[1]%/%step,y+cre_site[2]%/%step)
        a <- p$b>=x[1] & p$b<x[2]
        pos <- (p$a[a]-y)*step
        counts <- p$n[a]
    }
    site <- function(span) {
        starts <- seq(span[1],span[2]-step,by=step)
        j <- match(pos,starts)
        ok <- !is.na(j)
        data.table(library=id,start=starts,contacts=weighted_counts(j[ok],counts[ok],length(starts)))
    }
    hotspot <- site(cre_site)
    baseline <- site(control_site)
    estimates <- data.table(library=id,del_bin1_ratio=hit[1],del_bin2_ratio=hit[2],del_mean_ratio=mean(hit),
             cre_chimera_pairs=sum(hotspot$contacts),atoh1_x_chr8_median_bg=median(baseline$contacts),
             local_median=med,source=file,total=index$total)
    list(coverage=d,cre=rbindlist(list(insertion=hotspot,background=baseline),idcol="region"),estimates=estimates)
}
records <- lapply(libraries$library,score)
labels <- rbindlist(lapply(records,"[[","estimates"))
print(labels[,.(library,del_mean_ratio,cre_chimera_pairs,atoh1_x_chr8_median_bg)])
write_precise(labels,file.path(out,"genotype_labels.tsv"))
write_precise(rbindlist(lapply(records,"[[","coverage")),file.path(out,"deletion_coverage.tsv"))
write_precise(rbindlist(lapply(records,"[[","cre")),file.path(out,"cre_counts.tsv"))
cat("Saved Bap1 and insertion-site checks in",out,"\n")
