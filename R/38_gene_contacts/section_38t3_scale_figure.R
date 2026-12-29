# 38_gene_contacts/section_38t3_scale_figure.R
# Is the repeated change mainly shared by genes or specific to positions?
# Unit  the fraction of cross-batch covariance and an adult pool difference
# Inputs  38p1 covariance decomposition, 38q1 within-gene change at each tail
# Outputs  tables/synthesis/{between_genes,activity_extremes,activity_pools}.tsv
#          and figures/gene_scale.pdf
# Working directory  research/R
# Rscript 38_gene_contacts/section_38t3_scale_figure.R

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
out <- file.path(input,"synthesis")
dir.create(out, showWarnings = FALSE)
figure <- "38_gene_contacts/figures/gene_scale.pdf"
marks <- c(F="5hmCG share", H="5hmCG", M="5mCG", T="Modified CG")
pools <- c("F1","F2","M1","M2")
colors <- c(low="#556D80", high="#087962")

# 38t3.1  Measure repeated change in genes with six or more intervals -------
# When one gene carries much the same change throughout its body, more
# covariance between batches is carried by the gene mean.
covariance <- fread(file.path(input, "anatomy.tsv"))
shares <- covariance[sample == "six" & weight == "gene" & stat == "share_between" & mark %in% names(marks)]
shares[, order := 5L - match(mark, names(marks))]
shares[, between := 100 * mean]
shares[, within := 100 - between]
shares[, lower := 100 * lo]
shares[, upper := 100 * hi]
setorder(shares, -order)
stopifnot(nrow(shares) == 4L, all(shares$between >= 0 & shares$between <= 100))
print(shares[, .(mark,bins,genes,between,within,lower,upper)])
write_precise(shares, file.path(out,"between_genes.tsv"))

# 38t3.2  Among genes with a normal expression reference, rank positions ----
# The high and low sets are the extremes of normal P20 acetylation within
# each gene. Each contributes one gene mean regardless of its length.
effects <- fread(file.path(input,"local_effects.tsv"))
tails <- effects[scope == "all" & selection == "ac20" & match == "unrestricted" &
                 side %in% c("high","low") & feature %in% names(marks)]
tails[, x := match(feature,names(marks)) + ifelse(side == "low",-.18,.18)]
tails[, tip := ifelse(estimate > 0, pmax(hi,F1,F2,M1,M2) + .24, pmin(lo,F1,F2,M1,M2) - .24)]
points <- melt(tails, id.vars = c("side","feature","x"), measure.vars = pools,
               variable.name = "pool", value.name = "change")
points[, x := x + c(-.097,-.051,.051,.097)[match(pool,pools)]]
stopifnot(nrow(tails) == 8L, max(abs(rowMeans(tails[, ..pools]) - tails$estimate)) < 1e-10)
print(tails[, .(feature,side,genes,estimate,lo,hi)])
write_precise(tails, file.path(out,"activity_extremes.tsv"))
write_precise(points, file.path(out,"activity_pools.tsv"))

# 38t3.3  Display the two denominators explicitly --------------------------
style <- theme_minimal(base_size = 11) + theme(
    panel.grid.minor = element_blank(), plot.title = element_text(face="bold",size=12,colour="#132F46"),
    plot.subtitle = element_text(size=10, margin=margin(b=10)),
    legend.position = "bottom", legend.title = element_blank(), axis.title.x = element_blank(),
    plot.margin = margin(8,12,10,8))
bars <- ggplot(shares) +
    geom_rect(aes(xmin=0, xmax=between, ymin=order-.27, ymax=order+.27, fill="Between genes")) +
    geom_rect(aes(xmin=between, xmax=100, ymin=order-.27, ymax=order+.27, fill="Within genes")) +
    geom_segment(aes(x=lower,xend=upper,y=order+.32,yend=order+.32), linewidth=.75, colour="#556D80") +
    geom_text(aes(x=between/2, y=order, label=sprintf("%.0f%%",between)),
              colour="white",fontface="bold",size=3.5) +
    geom_text(aes(x=between+within/2, y=order, label=sprintf("%.0f%%",within)),
              colour="#132F46",fontface="bold",size=3.5) +
    scale_fill_manual(values=c("Between genes"="#132F46","Within genes"="#C9DFE8")) +
    scale_x_continuous(breaks=seq(0,100,25), labels=function(x) paste0(x,"%"), expand=expansion(.015)) +
    scale_y_continuous(breaks=4:1, labels=unname(marks), limits=c(.5,4.5)) +
    labs(title="A    What fraction is shared at gene level?", y=NULL,
         subtitle=sprintf("%s intervals across %s equally weighted genes",
            format(shares$bins[1],big.mark=","), format(shares$genes[1],big.mark=","))) +
    style + theme(panel.grid.major.y=element_blank())
dots <- ggplot(tails,aes(x,estimate,colour=side)) +
    geom_hline(yintercept=0, colour="#91AAB6") +
    geom_errorbar(aes(ymin=lo,ymax=hi),width=.1,linewidth=.65) +
    geom_point(aes(shape=side),size=2.9) +
    geom_point(data=points,aes(x,change),shape=1,size=2,stroke=.85,show.legend=FALSE) +
    geom_text(aes(y=tip,label=sprintf("%+.2f",estimate)),fontface="bold",size=3.1,show.legend=FALSE) +
    scale_colour_manual(values=colors, breaks=names(colors), labels=c("Lower H3K27ac","Higher H3K27ac")) +
    scale_shape_manual(values=c(low=16,high=15),breaks=names(colors), labels=c("Lower H3K27ac","Higher H3K27ac")) +
    scale_x_continuous(breaks=1:4,labels=c("5hmCG\nshare","5hmCG","5mCG","Modified\nCG"),limits=c(.46,4.54)) +
    scale_y_continuous(breaks=-2:2,limits=c(-2.95,2.97)) +
    labs(title="B    Are the changes uniform inside a gene?",
         subtitle=sprintf("Highest and lowest P20 H3K27ac fifths in %s genes",format(tails$genes[1],big.mark=",")),
         y="Mutant minus control (percentage points)") +
    style + theme(panel.grid.major.x=element_blank())
page <- (bars | dots) + plot_annotation(
    title="A gene average captures more of the change in 5hmCG share",
    subtitle="Each adult DNA measurement uses the same 5 kb positions within a panel.",
    caption=paste0("A    Bars split the covariance of changes across the two adult DNA batches. ",
                   "The line above each bar shows the 95% chromosome interval.\n",
                   "B    Open circles show pool contrasts. Whiskers show 95% chromosome intervals. ",
                   "The two sets differ in starting DNA modification."),
    theme=theme(plot.title=element_text(face="bold",size=17,colour="#132F46"),
                plot.subtitle=element_text(size=11),plot.caption=element_text(hjust=0,size=9.5,lineheight=1.4),
                plot.margin=margin(15,18,15,18),plot.background=element_rect(fill="white",colour=NA)))
ggsave(figure,page,width=12.5,height=6.2,device=grDevices::cairo_pdf)
cat("Saved",figure,"and both source panels in",out,"\n")
