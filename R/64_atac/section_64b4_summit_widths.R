# 64_atac/section_64b4_summit_widths.R
# Which summit windows were combined, and how near were they to the appended positions?
# Unit    One full laboratory row, peak-table summit or heatmap interval.
# Inputs  64b report set, 64b2 exported rows and 64b3 annotation membership.
# Outputs 64_atac/tables/{summit_widths,summit_proximity,autosomal_summary,
#         alternate_annotation}.tsv, plus the complete positions in 64b and 64b2.
# From research/R run   Rscript 64_atac/section_64b4_summit_widths.R

source("shared/precision.R")
folder <- "64_atac/tables"
reports <- readRDS(file.path(folder,"reports.rds"))
figure <- read.delim(file.path(folder,"artifact_membership.tsv.gz"))
annotation <- read.delim(file.path(folder,"annotations.tsv.gz"))
data.table::setDTthreads(1L)
summit <- reports$summit
peak <- reports$full

# 1. The usual width is 401 inclusive bases. Larger widths
# identify merged windows. Keep selected rows and sign counts
# within this exception rather than rounding them into one class.
w <- summit$width
merged <- w!=401L
called <- summit$FDR<.05
quarts <- quantile(w,c(.25,.5,.75),type=7,names=FALSE)
width <- data.frame(rows=length(w),mean=mean(w),sd=sd(w),min=min(w),
          lower=quarts[1],median=quarts[2],upper=quarts[3],max=max(w),
          ordinary=sum(!merged),merged=sum(merged),selected=sum(merged & called),
          up=sum(merged & called & summit$Fold>0),down=sum(merged & called & summit$Fold<0))
print(width)
print(head(summit[merged,c("rid","seqnames","start","end","width","Fold","FDR")]))
write_precise(width,file.path(folder,"summit_widths.tsv"))

# 2. This comparison is intentionally weaker than both-end key
# identity. Use any full-peak summit, irrespective of its FDR.
# Preserve the three possible start matches for every plotted gain.
a <- subset(figure,endsWith(artifact,"/genomewide_plots/ATAC_up.bed"))
starts <- with(peak,paste(Summit_Chr,Summit_Start))
a$minus <- paste(a$chr,a$start-1L) %in% starts
a$exact <- paste(a$chr,a$start) %in% starts
a$plus <- paste(a$chr,a$start+1L) %in% starts
a$near <- a$minus | a$exact | a$plus
print(table(a$near))
write_precise(a[c("row","chr","start","end","minus","exact","plus","near")],
              file.path(folder,"summit_proximity.tsv"))

# 3. The auditor discarded non-autosomal rows before counting
# template spans. Separate chrX and chrY to recover the full
# test population without changing significance or testing again.
group <- ifelse(grepl("^chr[0-9]+$",peak$Peak_Chr),"autosomal",peak$Peak_Chr)
call <- peak$FDR<.05
stats <- aggregate(data.frame(n=rep(1L,nrow(peak)),called=call,up=call & peak$Fold>0,
                        down=call & peak$Fold<0),list(group=group),sum)
print(stats)
write_precise(stats,file.path(folder,"autosomal_summary.tsv"))

# 4. The review combined downstream rows with the remainder.
# Recover the counts and shares using that grouping and the complete
# annotation denominator for each direction.
x <- subset(annotation,run=="fullpeak")
x$verification[x$verification=="other"] <- "Other"
x$group[x$group=="not significant"] <- "ns"
m <- table(x$group,x$verification)
alternate <- as.data.frame(m,stringsAsFactors=FALSE)
names(alternate) <- c("group","annotation","count")
alternate$denominator <- as.integer(rowSums(m)[alternate$group])
alternate$percentage <- 100*alternate$count/alternate$denominator
print(m)
write_precise(alternate,file.path(folder,"alternate_annotation.tsv"))
cat("Saved interval widths, summit start matches and denominator checks in",folder,"\n")
