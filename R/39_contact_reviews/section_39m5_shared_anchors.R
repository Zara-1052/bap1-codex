# 39_contact_reviews/section_39m5_shared_anchors.R
# When a weakened and strengthened Polycomb loop share an anchor, is the strengthened loop shorter?
# Unit  a group of nearby or overlapping anchors, with median span per direction
# Inputs  30d adult and P13 calls, 30e historical fits, 30f BED-correct control overlaps
# Outputs  39_contact_reviews/tables/{shared_spans.tsv,shared_coverage.tsv,
#          shared_span_groups.tsv.gz,shared_summary.tsv} and figures/shared_spans.pdf
# Working directory  research/R. Rscript 39_contact_reviews/section_39m5_shared_anchors.R

suppressPackageStartupMessages({library(data.table);library(GenomicRanges);library(ggplot2)})
source("31_panels/panel_intervals.R")
source("34_regional/figure_values.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
figures <- "39_contact_reviews/figures"
dir.create(figures,showWarnings = FALSE)
loops <- fread("30_loops/tables/lab_loops.tsv.gz")
definitions <- c("both_anchors","either_anchor")
methods <- c("grid20","touching","overlap")

# 39m5.1  Apply the Fig 3C H3K27me3 rule, separate from Fig 2F ----------
# Here both ends must lack H3K27ac. Either one or both can carry
# H3K27me3. Promoter status is irrelevant to this particular comparison.
# In both versions the code that formed these flags used BED overlaps.
labels <- function(x, annotation) {
    i <- annotation[x,on = .(chrom = chr1,start = start1,end = end1), which = TRUE]
    j <- annotation[x,on = .(chrom = chr2,start = start2,end = end2), which = TRUE]
    stopifnot(!anyNA(i),!anyNA(j))
    neither <- !(annotation$ac[i] | annotation$ac[j])
    x[, `:=`(both_anchors = neither & annotation$me3[i] & annotation$me3[j],
              either_anchor = neither & (annotation$me3[i] | annotation$me3[j]))]
    x
}
anchor_rows <- function(selected) {
    x <- rbindlist(lapply(1:2,function(side) {
        selected[, .(loop_id, chrom = chr1, start = get(paste0("start",side)),
                   end = get(paste0("end",side)), span, direction, side)]
    }))
    x[, key20 := paste0(chrom,":",((start + end) %/% 40000L)*20000L)]
    x
}

# 39m5.2  Compare the inspected 20 kb grid and the later cluster rule -----
# bioframe.cluster with its default min_dist = 0 also joins intervals
# meeting at one boundary. Count true half-open overlap separately.
cluster_label <- function(x, method) {
    if (method == "grid20") return(x$key20)
    groups <- GenomicRanges::reduce(as_ranges(x),min.gapwidth = if (method == "touching") 1L else 0L,
                                    with.revmap = TRUE)
    coordinates <- as_bed(groups)
    keys <- with(coordinates,paste0(chrom,":",start,"-",end))
    id <- character(nrow(x))
    id[unlist(groups$revmap)] <- rep(keys,lengths(groups$revmap))
    stopifnot(all(nzchar(id)))
    id
}
# SciPy's historical signed-rank test uses the exact null with distinct
# nonzero ranks up to 50 pairs and a normal approximation without continuity
# correction for larger samples. Keep ties and the actual statistic visible.
signed_rank <- function(lost, gained) {
    difference <- lost - gained
    n <- length(difference)
    nonzero <- difference[difference != 0]
    ranks <- rank(abs(nonzero),ties.method = "average")
    w <- sum(ranks[nonzero > 0])
    ties <- anyDuplicated(abs(nonzero)) > 0L
    if (n <= 50L && !ties && n == length(nonzero)) {
        p <- min(1, 2 * min(psignrank(w,n),psignrank(w-1,n,lower.tail = FALSE)))
        method <- "exact"
    } else if (n <= 13L) {
        possible <- 0
        for (weight in ranks) possible <- c(possible,possible+weight)
        p <- min(1,2 * min(mean(possible <= w),mean(possible >= w)))
        method <- "sign assignments"
    } else {
        variance <- sum(ranks^2) / 4
        p <- 2 * pnorm(-abs(w - sum(ranks)/2) / sqrt(variance))
        method <- "normal"
    }
    data.table(method_p = method, ties, zero = sum(difference == 0), W = w, paired_wilcoxon_p = p)
}

# 39m5.3  Keep the two direction-specific medians in each shared group ----
assignments <- counts <- summaries <- matched <- list()
for (stage in c("adult","P13")) {
    marks <- fread(file.path("30_loops/tables",paste0(stage,"_anchor_labels.tsv.gz")))
    earlier <- fread(file.path("30_loops/tables",paste0(stage,"_refits.tsv.gz")))[rule == "historical"]
    earlier[, `:=`(loop_id = paste(resolution,old_id,sep = "_"), span = abs(start2-start1))]
    # The older P13 result predates replacement of minimum-FDR choices.
    # Keep the corresponding 30e refit distinct from the two finer sets.
    for (version in c("lab","bed","earlier")) {
        selected_loops <- if (version == "earlier") earlier else loops[age == stage & mask == version]
        x <- labels(selected_loops[direction != "non_significant"],marks)
        for (definition in definitions) {
            selected <- x[which(x[[definition]])]
            ends <- anchor_rows(selected)
            for (method in methods) {
                key <- data.table(stage,version,polycomb_def = definition,method)
                ends[, anchor := cluster_label(ends,method)]
                summary <- ends[, .(n_lost = sum(direction == "down_in_mutant"),
                       n_gained = sum(direction == "up_in_mutant"),
                       lost_span = median(as.numeric(span[direction == "down_in_mutant"])),
                       gained_span = median(as.numeric(span[direction == "up_in_mutant"]))), by = .(chrom,anchor)]
                shared <- summary[n_lost > 0 & n_gained > 0]
                counts[[length(counts)+1L]] <- cbind(key,loops = nrow(selected),distinct = nrow(summary),shared = nrow(shared))
                assignments[[length(assignments)+1L]] <- cbind(key,copy(ends))
                if (!nrow(shared)) next
                shared[, shorter := gained_span < lost_span]
                matched[[length(matched)+1L]] <- cbind(key,shared)
                estimates <- shared[, .(n_shared = .N,n_shorter = sum(shorter),n_longer = sum(!shorter),
                 strictly_longer = sum(gained_span > lost_span), equal = sum(gained_span == lost_span),
                 median_lost_Mb = median(lost_span) / 1e6,median_gained_kb = median(gained_span) / 1e3,
                 pct_shorter = mean(shorter)*100)]
                summaries[[length(summaries)+1L]] <- cbind(key,estimates,signed_rank(shared$lost_span,shared$gained_span))
            }
        }
    }
}
pairs <- rbindlist(matched)
estimates <- rbindlist(summaries)
print(estimates[, .(stage,version,polycomb_def,method,n_shared,n_shorter,median_lost_Mb,median_gained_kb,paired_wilcoxon_p)])
write_precise(rbindlist(assignments),file.path(out,"shared_span_groups.tsv.gz"))
write_precise(rbindlist(counts),file.path(out,"shared_coverage.tsv"))
write_precise(pairs,file.path(out,"shared_spans.tsv"))
write_precise(estimates,file.path(out,"shared_summary.tsv"))

# 39m5.4  Draw the earlier and revised rules on a common log scale ---------
selected <- pairs[stage == "adult" & version == "lab"]
plot <- melt(selected, id.vars = c("method","polycomb_def","anchor","shorter"),
             measure.vars = c("lost_span","gained_span"),value.name = "span",variable.name = "direction")
plot[, method := factor(method,levels = methods,labels = c("20 kb midpoint bins","Touching or overlapping","Strict overlap"))]
plot[, polycomb_def := factor(polycomb_def,levels = definitions,labels = c("Both ends","Either end"))]
plot[, direction := factor(direction,levels = c("lost_span","gained_span"),labels = c("Weakened","Strengthened"))]
typical <- plot[, .(span = median(span)),by = .(method,polycomb_def,direction)]
figure <- ggplot(plot,aes(direction,span/1e6,group = anchor,colour = shorter)) +
    geom_line(alpha = .46,linewidth = .42) + geom_point(size = .9,alpha = .46) +
    geom_line(data = typical,aes(direction,span/1e6,group = 1),colour = ink,linewidth = 1.1,inherit.aes = FALSE) +
    geom_point(data = typical,aes(direction,span/1e6),shape = 23,size = 2.8,fill = "white",colour = ink,inherit.aes = FALSE) +
    facet_grid(polycomb_def ~ method) + scale_y_log10(breaks = c(.05,.2,1,5,20,80)) +
    scale_colour_manual(values = c("TRUE" = blue,"FALSE" = rust),labels = c("FALSE" = "Longer or equal","TRUE" = "Shorter")) +
    labs(title = "Loop span at shared adult anchors", subtitle = "H3K27me3 required on both or either end, with neither end acetylated",
         x = NULL,y = "Loop span (Mb, logarithmic scale)",
         caption = "One line per shared group. Endpoints are the median spans among weakened and strengthened loops. Diamonds give the median across groups.") +
    axis_theme + theme(panel.grid.major.y = element_line(colour = "#dfe7ed",linewidth = .35),
          strip.text = element_text(size = 10,face = "bold"),plot.title = element_text(size = 16))
ggsave(file.path(figures,"shared_spans.pdf"),figure,width = 11.8,height = 7.9,device = cairo_pdf,bg = "white")
cat("Saved",file.path(figures,"shared_spans.pdf"),"and candidate spans in",out,"\n")
