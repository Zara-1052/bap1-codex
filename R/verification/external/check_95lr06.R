# Rscript verification/external/check_95lr06.R
# Rerun replay_95_review.py before this check. Compare the exact decimal
# text within its phrase. A correct number elsewhere cannot satisfy a row.
d <- "95_lab_review/tables"
fetch <- function(name) read.delim(file.path(d,paste0(name,".tsv")), check.names = FALSE)
root <- file.path("verification/external/iterations/95", Sys.getenv("BAP1_REVIEW_PRINT","print1"))
pages <- lapply(1:2, function(i) gsub("[[:space:]]+", " ",
    paste(readLines(file.path(root,paste0("page",i,".txt"))),collapse=" ")))
fmt <- function(x) format(x, big.mark=",", trim=TRUE, scientific=FALSE)
signed <- function(x) sub("-", "−", sprintf("%+.2f", x), fixed=TRUE)
observed <- list()
look <- function(page, label, expected) {
    stopifnot(length(expected)==1L,nzchar(expected))
    index <- regexpr(expected,pages[[page]],fixed=TRUE)
    data.frame(page, label, expected, first=as.numeric(index), matched=index>0)
}
levels <- subset(fetch("window_levels"),mode=="core")
stopifnot(length(unique(round(levels$P12_control)))==1L,
          length(unique(round(levels$adult_control)))==1L, all(levels$hmCG_points<0))
observed$ages <- look(1,"early and adult controls",sprintf(
    "rise from about %.0f%% modified CG at P12 to %.0f%% in adults",
    levels$P12_control[1],levels$adult_control[1]))
observed$mut <- look(1,"adult mutants",sprintf(
    "reach about %.0f%% where H3K4me3 and RING1B increase together, and %.0f%% where H3K27ac decreases",
    levels$adult_mutant[levels$group=="KR"],levels$adult_mutant[levels$group=="Ac"]))
contrasts <- fetch("adult_contrasts")
core <- subset(contrasts,mode=="core")
ub <- subset(contrasts,mode=="positive")
observed$main <- look(1,"primary window", paste("Matched on normal DNA and genomic features",
                          signed(core$KR), signed(core$Ac)))
observed$matched <- look(1,"positive reads",paste("positive H2AK119ub read changes",
                          signed(ub$KR), signed(ub$Ac)))
common <- subset(contrasts,mode=="common")
gaps <- abs(common$KR_minus_Ac[match(c("calibrated","full"),common$model)])
stopifnot(all(unlist(common[common$model=="full",c("KR","Ac")]) < 0))
observed$adjust <- look(1,"common adjustment",sprintf("reduces the gap from %.2f to %.2f points",
                                         gaps[1],gaps[2]))
cov <- fetch("site_coverage")
observed$mass <- look(1,"retained weight",sprintf("%.0f–%.0f%% of the original matched weight",
                      min(cov$min_weight_pct),max(cov$max_weight_pct)))
effects <- fetch("strand_effects")
legend <- c(T="Total · evoC",EM="Total · EM-seq",M="5mCG · evoC",H="5hmCG · evoC")
for (arm in c("KR","Ac")) {
    one <- cov[cov$arm == arm,]
    text <- with(one,paste0(fmt(min_sites),"–",fmt(max_sites)," CpGs in ",fmt(min_windows),"–",
                            fmt(max_windows)," windows Adult control total (evoC) ",
                            sprintf("%.1f%%",adult_control_pct)))
    observed[[arm]] <- look(1,arm,text)
    for (name in names(legend)) {
        x <- effects[effects$arm == arm & effects$assay == name, ]
        pair <- signed(x$value[match(c("mean","slope"),x$metric)])
        key <- paste(arm,name)
        observed[[key]] <- look(1,key,paste(legend[name],pair[1],pair[2]))
    }
}
# Each pair of printed effects must sit within its own group in assay order.
blocks <- do.call(rbind,observed[7:16])
stopifnot(all(diff(blocks$first)>0))
frac <- function(x,n) paste0(fmt(x),"/",fmt(n))
loss <- subset(fetch("loss_rates"),region=="full")
selected <- subset(loss,normal_loss)
others <- subset(loss,!normal_loss)
observed$loss <- look(2,"loss recurrence",paste("losses recur at",frac(selected$losses,selected$n),
                          "normal losses vs",frac(others$losses,others$n),"others"))
peak <- subset(fetch("compartment_rates"),version=="cap")
drawing <- fetch("displayed_compartment")
observed$contacts <- look(2,"compartment",with(peak,paste("A overlaps",frac(hits,n),
    "H2AK119ub gains and",frac(comparison_hits,comparison_n),"other tested peaks")))
observed$contact_changes <- look(2,"sign reversal",paste("odds ratio changes from",
                         signed(drawing$log2OR),"to",signed(peak$log2OR)))
gst <- fetch("gst_versions")
observed$old <- look(2,"selected GST",sprintf("Retire the \u00A774 odds ratio of %.2f",gst$odds[gst$definition=="historical"]))
observed$near <- look(2,"nearest",sprintf("nearest-peak odds ratio is %.2f",gst$odds[gst$definition=="nearest"]))
local <- subset(gst, definition=="local")
observed$local <- look(2,"local assignments",with(local, paste(frac(gain_hits,gains),"joint calls vs",
                     frac(other_hits,others),"for higher 5mCG and lower 5hmCG")))
observed$limits <- look(2,"odds with interval",with(local, sprintf("odds ratio %.2f [%.2f, %.2f]",
                                                  odds,genomic_lo,genomic_hi)))
calls <- fetch("peak_calls")
gain <- subset(calls,Annotation=="K119ub_Up")
below <- subset(calls,Annotation=="K119ub_Invariant")
observed$up <- look(2,"supported 5mCG increase",paste(frac(gain$higher,gain$n),
    "have a supported 5mCG increase vs",frac(below$higher,below$n),"below the H2AK119ub"))
observed$down <- look(2,"decrease",paste("Another",fmt(gain$lower),"of those",fmt(gain$n),
                                      "have a supported decrease"))
switch <- fetch("changed_decisions")
stopifnot(nrow(switch)==11L)
observed$boundary <- look(2,"changed calls","changes eleven test calls across all four gene and peak collections")
tet <- fetch("tet_workbook")
stopifnot(all(tet$padj >= .05),identical(tet$gene_symbol,c("Tet1","Tet2","Tet3")))
observed$tet <- look(2,"workbook",do.call(sprintf,c("Tet1, Tet2 and Tet3 are %+.3f, %+.3f and %+.3f",
                                                as.list(tet$log2FoldChange))))
e <- fetch("equal_sizes")
both <- subset(e,criterion=="q_and_1.5_fold")
q <- subset(e,criterion=="q_only")
stopifnot(sum(q$higher)==0L,nrow(q)==nrow(both))
observed$subsets <- look(2,"five per group",paste(frac(sum(both$higher),nrow(both)),
    "adult subsets have more discoveries at q < .05 plus a 1.5-fold cutoff. At q < .05 alone, none do"))
hits <- fetch("interaction_hits")
observed$interaction <- look(2,"interactions",paste("Among",nrow(hits),
                 "genes with an age interaction,",sum(hits$larger_early),"have a larger early estimate"))
evidence <- do.call(rbind,observed)
data.table::fwrite(evidence,"verification/external/95lr06.tsv",sep="\t")
print(evidence[!evidence$matched,])
stopifnot(all(evidence$matched))
print(table(evidence$page))
