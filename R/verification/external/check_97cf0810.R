# Rscript verification/external/check_97cf0810.R
# Conference JPEGs are listed by PDF object reference, including plots
# obscured by later layers. Test transcribed labels against the calculated
# values. There are no reliable per-dot IDs in the JPEG format.
source("shared/precision.R")
suppressPackageStartupMessages(library(dplyr))
tables <- "97_conference/tables"
files <- "verification/external/iterations/97/conference1"
meta <- read.delim(file.path(files,"panels.tsv"))
old <- function(name) read.delim(file.path(tables,paste0(name,".tsv")))
checks <- list()
observed <- function(reference,field,calculated,transcribed) {
    stopifnot(length(calculated)==length(transcribed))
    data.frame(reference,field,entry=seq_along(calculated),calculated=as.character(calculated),
         transcribed=as.character(transcribed),match=as.character(calculated)==as.character(transcribed))
}
d <- old("directions")
d <- d[match(c("5mCG","5hmCG"),d$mark),]
checks$dual <- observed(92,"significant and dominant fraction",c(d$significant,
           round(100*c(d$increased[1],d$decreased[2])/d$significant)),c(10775,11484,70,83))
q <- old("quadrant_counts")
checks$quadrants <- observed(93,"both calls Q1 to Q4",c(q$n,round(q$pct,1)),
                               c(411,1255,116,6589,4.9,15,1.4,78.7))
checks$effects <- observed(94,"net and conditional",c(d$significant,d$increased[1],d$decreased[2],
        round(c(d$mean_significant,d$mean_increase[1],d$mean_decrease[2]),2)),
        c(10775,11484,7513,9521,1.72,-1.66,3.45,-2.29))
state <- old("state_totals")
order <- c("Active_Promoter","Repressed_Promoter","Bivalent_Promoter","Polycomb",
           "Active_Enhancer","Poised_Enhancer","Unmarked")
for (mark in c("5mCG","5hmCG using 5mCG list")) {
    z <- filter(state,definition==mark)
    pct <- z$pct[match(order,z$state)]
    printed <- if (mark=="5mCG") c(93,94,52,48,93,91,36,64,31,69) else c(97,85,34,66,88,96,86,88)
    pieces <- if (mark=="5mCG") rbind(100-pct,pct) else rbind(pct,100-pct)
    checks[[mark]] <- observed(103,mark,round(pieces[pieces>15]),printed)
}
forest <- filter(old("coefficients"),version=="as_printed",term!="(Intercept)") %>% arrange(desc(or))
checks$forest <- observed(104,"conditional on other three",round(forest$or,2),c(4.71,1.44,.48,.22))
pc <- old("compartment_tests") %>% arrange(desc(odds_ratio))
checks$comp <- observed(105,"compartment odds",round(pc$odds_ratio,1),c(13.6,9.8,3,1.7))
stats <- old("scatter_summary")
checks$scatter <- observed(115,"paired scatter",c(stats$n,sprintf("%.3f",stats$rho),sprintf("%.2e",stats$p)),
                           c("5961","-0.249","9.36e-85"))
for (ref in c(116,117)) {
    rna <- ref==116
    label <- if (rna) "RNA" else "ATAC v321 as_printed"
    cells <- filter(old("heatmap_cells"),analysis==label) %>% arrange(M,desc(other))
    fitted <- filter(old("heatmap_tests"),analysis==label)
    displayed <- if (rna) c(342,63,170,900,141,264,371,699,2.43,.24,.46,1.29) else
                            c(1119,129,772,938,798,450,1093,617,1.40,.29,.71,1.52)
    checks[[label]] <- observed(ref,"counts expected and O/E",c(cells$observed,cells$printed_expected,
                                round(cells$observed_over_expected,2)),displayed)
    checks[[paste0(label," odds")]] <- observed(ref,"Fisher test",
        c(sprintf("%.2f",fitted$odds),sprintf("%.2e",fitted$p)),
        if (rna) c("0.03","6.56e-136") else c("0.09","1.99e-150"))
}
p <- data.table::fread(file.path(tables,"volcano_gst.tsv.gz"),data.table=FALSE)
checks$volcano <- observed(127,"peak calls",c(sum(p$direction=="gain"),sum(p$direction=="loss")),c(7686,1200))
counts <- old("overlap_bars") %>% arrange(direction,desc(probe))
odds <- subset(old("overlap_tests"),name=="historical")
checks$overlap <- observed(128,"GST overlap",c(round(counts$percent,1),round(odds$odds,2),sprintf("%.1e",odds$p)),
                               c("7.2","1.9","5.1","6.9","5.13","1.3e-33"))
ages <- filter(old("age_counts"),direction!="below") %>% arrange(direction,genotype)
checks$age <- observed(129,"age tests",c(ages$n,round(ages$n[2]/ages$n[1],1)),
                  c(10930,23117,2822,10646,2.1))
a <- subset(old("age_enrichment"),version=="v321" & definition=="historical")
checks$gene <- observed(130,"age overlap",with(a,c(mut_unique_aging_n,coordinated_n,overlap_observed,
                      sprintf("%.1f",overlap_expected),sprintf("%.2f",odds_ratio),sprintf("%.1e",p_value))),
                      c("1282","6069","543","372.0","1.88","9.0e-26"))
result <- left_join(bind_rows(checks),meta[c("page","reference","file")],by="reference",relationship="many-to-one")
write_precise(result,"verification/external/97cf0810.tsv")
print(filter(result,!match))
print(count(result,page,reference))
stopifnot(all(result$match),setequal(result$reference,setdiff(meta$reference,114)))
