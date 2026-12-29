# Rscript verification/contacts/check_39o.R
# Exact gene populations, eligible loop counts, age and genotype labels,
# colors, dot placement and displayed rounding. Use 2e-9 for independent
# rank products and Welch limits, and 5.01e-12 relative on the %.12g
# released figure tables that include large sums of contact scores.
source("verification/contacts/compare.R")
root <- "39_contact_reviews/tables"
folder <- file.path(root,"synthesis")
work <- "38_gene_contacts/tables/synthesis"
source_table <- "../synthesis/data"
contacts <- "../reviews/synthesis_contacts/results"
studies <- "../investigations/gene_contacts/results"
actual <- function(id) fread(file.path(folder,paste0(id,".tsv")))
old <- function(id) fread(file.path(source_table,paste0(id,".tsv")))
tests <- list()
ranges <- actual("contact_ranges")
matched <- actual("contact_matched")
tests$ranges <- check_columns(ranges,old("contact_ranges"),"twelve P13 ranges",c("group","target"),
        tolerance=2e-9,exact=c("rows","genes","chromosomes"))
tests$paired <- check_columns(matched,old("contact_matched"),"four matched preferences",c("favored","target"),
        tolerance=2e-9)
direct <- fread(file.path(work,"control_agreement.tsv"))[assignment=="pooled" & startsWith(group,"range")]
tests$direct <- check_columns(ranges,direct[,.(group,target,rows,genes,value=rho_gap)],"direct rank gaps",
        c("group","target"),tolerance=2e-9,exact=c("rows","genes"))
arms <- readRDS(file.path(root,"paired_weights/strong_lag.rds"))$arms
stopifnot(nrow(arms$same)==8817L,nrow(arms$other)==6457L,uniqueN(arms$same$focal)==237L)
# Both sides use the same 237 genes and compare the same lag and partner
# within a stratum. A gene may appear on many separate rows.
unit <- function(x) x[,.(mass=sum(weight)),by=.(focal,partner,steps)]
tests$balance <- check_columns(unit(arms$same),unit(arms$other),"exact separation match",
       c("focal","partner","steps"),tolerance=1e-12)
labels <- actual("contact_labels")
stopifnot(all(labels$genes==ranges[target=="T"][order(bin)]$genes),
          all(labels$rows==ranges[target=="F"][order(bin)]$rows),
          all(ranges$x>-.48 & ranges$x<5.48),all(matched$x>-.55 & matched$x<1.55),
          min(ranges$lo,matched$lower)>-.21,max(ranges$hi,matched$upper)<.60)

# The artifact and gene review refer to different control and shared
# subsets. Check exact membership and both sides of the association.
r <- actual("four_groups")
printed <- fread(file.path(studies,"mutant_response.tsv"))[condition=="other_1.5" & group=="all_four"]
stopifnot(all(printed$rows==14300L),all(printed$genes==449L))
q <- dcast(printed[target %in% c("F","T") & stat %in% c("rho_same","rho_other","rho_gap","closer")],
           target+rows+genes~stat,value.var="value")
tests$rank <- check_columns(r[target!="F-T"],q,"brief gene weights","target",tolerance=2e-9,
        exact=c("genes","rows"))
models <- actual("control_models")
prior <- fread(file.path(studies,"reference_comparisons.tsv"))
tests$models <- check_columns(models,prior[group=="P13_other15" & stat=="rho_gap" &
         target %in% models$target & model %in% models$model],"P13 adjustment comparison",c("model","target"),
         tolerance=2e-9,exact=c("rows","genes","chromosomes"))
gap <- models[target=="F-T"]
stopifnot(all(gap$genes==592L),all(gap$rows==28169L),
    all(round(gap[match(c("raw","P12","granule","acetyl","external"),model),value],3)==
        c(.320,.245,.106,.115,.037)))
all_ranges <- actual("all_ranges")
keys <- c("band","sample")
prior <- fread(file.path(contacts,"by_library.tsv"))[panel=="hub" & scheme=="balanced" & omit=="none"]
tests$all <- check_columns(all_ranges,prior,"all 48 library ratios",keys,tolerance=1e-9,relative=1e-11,
        exact=c("n_pairs","all_bins","arms","chromosomes"))
dots <- actual("brief_contacts")
tests$dots <- check_columns(dots,old("brief_contacts"),"distant brief readback",keys,tolerance=1e-9,
        relative=5.01e-12,exact=c("n_pairs","all_bins","arms","chromosomes"))
tests$order <- check_columns(dots,old("brief_contacts"),"plotted order",
        fields=c("sample","band","genotype","age","ratio"),tolerance=1e-10)
changes <- actual("preference_changes")
level <- fread(file.path(contacts,"preference.tsv"))[panel=="hub"]
tests$changes <- check_columns(changes,level,"group changes and allocations",c("comparison","band"),
        fields=c("control","mutant","pct","pct_lo","pct_hi","two_sided_fraction"),
        tolerance=2e-9,exact="two_sided_fraction")
# Each of the seven adult gains contributes to two different fractions.
loop <- actual("loop_denominators")
stopifnot(all(loop$gained==231L),all(loop$both==9L),all(loop$both_gained==7L),all(loop$short_gains==7L))
pairs <- actual("strong_pair_ids")
stopifnot(nrow(pairs)==18L,all(pairs[direction=="up_in_mutant",short]))
tests$pairs <- check_columns(pairs[version=="lab"],pairs[version=="bed"],"BED recovery at the nine sites",
        c("chrom","start1","end1","start2","end2"),fields=c("direction","short"))
short <- actual("short_effects")
stopifnot(all(short[,abs(delta_log2[metric=="enrichment"]-delta_log2[metric=="margins"]-
         delta_log2[metric=="preference"]),by=version]$V1<1e-12))
tests$near <- check_columns(short[version=="lab"],fread(file.path(contacts,"short_loops.tsv"))[
        panel=="both_PC" & selection=="P13" & comparison=="adult" & scheme=="balanced"],
        "short candidate enrichment","metric",fields=c("pct","pct_lo","pct_hi","delta_log2"),tolerance=2e-9)
pc <- fread(file.path(contacts,"marks.tsv"))[assay=="pc1" & stage=="adult" & reference=="adult" & mask=="complete"]
tests$pc <- check_columns(actual("pc1_change"),pc,"adult PC1 adjustment","quantity",fields="delta",tolerance=1e-10)
study <- fread(file.path(contacts,"contrasts.tsv"))
tests$ratio <- check_columns(actual("ordinary_comparison"),study[panel=="hub_minus_ordinary" & band=="trans" &
       comparison=="adult" & scheme=="balanced" & metric=="preference"],
       "strong vs ordinary trans",fields=c("pct","pct_lo","pct_hi","two_sided_fraction"),
       tolerance=2e-9,exact="two_sided_fraction")
stopifnot(all(study[panel=="hub" & comparison=="adult_minus_P13" & band %in% c("long","trans") &
            metric=="preference" & scheme=="balanced",pct_lo<0 & pct_hi>0]))

# The signs and upper/lower rounding are also checked on both briefs.
text <- function(file,page=1L) system2("pdftotext",c("-layout","-f",page,"-l",page,file,"-"),stdout=TRUE)
check_labels <- function(lines,targets) {
    body <- gsub("−","-",paste(lines,collapse="\n"),fixed=TRUE)
    absent <- targets[!vapply(targets,grepl,logical(1),x=body,fixed=TRUE)]
    if (length(absent)) {print(absent);stop("Missing displayed value")}
}
shown <- r[target!="F-T"]
z <- r[target=="F-T"]
values <- c("14,300","449","430",sprintf("%.3f",c(shown$rho_same,shown$rho_other)),
    sprintf("%+.3f",c(shown$rho_gap,z$rho_gap)),sprintf("%.1f%%",shown$percent_closer),
    sprintf("%.3f",c(z$lo,z$hi)),sprintf("%.1f%%",changes[band %in% c("trans","long"),pct]))
previous <- readLines("verification/contacts/39o_previous_page3.txt")
for (version in list(previous,text("../Synthesis.pdf",3),text("39_contact_reviews/figures/contact_summary.pdf"))) {
    check_labels(version,values)
}
check_labels(text("39_contact_reviews/figures/contact_choice.pdf"),
        c("311,244","3,394","237",format(labels$genes,big.mark=",",trim=TRUE)))
check_labels(text("../synthesis/figures/contact_choice.pdf"),
        c("311,244","3,394","237",format(labels$genes,big.mark=",",trim=TRUE)))
write_comparisons(tests,"39o.tsv")
