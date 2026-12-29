# 30_loops/section_30l_pileup_membership.R
# Why were fewer gained and lost loops available for alignment than for the volcano?
# Unit  one loop, counted once per age and coordinate selection
# Inputs  30d later lab calls and 30e all alternative calls
# Outputs  tables/{pileup_candidates.tsv.gz,pileup_population.tsv}
# Working directory  research/R. Rscript 30_loops/section_30l_pileup_membership.R
# This reconstructs the population counts in the 2B manuscript note.

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "30_loops/tables"
ages <- c("adult","P13")
span_min <- 200000L
flank <- 100000L
later <- fread(file.path(out,"lab_loops.tsv.gz"))[mask=="lab"]
columns <- c("age","cluster","chr1","start1","end1","chr2","start2","end2","resolution","direction")

# 30l.1  Preserve the release in which each tested position was chosen
# The earlier note predates the change in ranking. Match positions
# by the component identifier within age rather than by a printed ID.
prior <- rbindlist(lapply(ages,function(tp) {
    x <- fread(file.path(out,paste0(tp,"_refits.tsv.gz")))
    x[rule %in% c("historical","finest"),c(columns,"rule"),with=FALSE]
}))
lab <- later[,..columns]
lab[,rule:="lab"]
d <- rbind(prior,lab)
stopifnot(!anyDuplicated(d,by=c("age","rule","cluster")),all(d$chr1==d$chr2))
d[,set := fcase(direction=="up_in_mutant","gained",direction=="down_in_mutant","lost",default="NS")]

# 30l.2  Retain a span of exactly two 100 kb flanks
# Both ends have the same width, so distances between starts and
# midpoints agree before the map grid is applied.
d[,span := start2-start1]
stopifnot(all(d$span>0),all(d$span==d$end2-d$end1))
d[,eligible := set!="NS" & span>=span_min]
print(d[span==span_min & eligible][1])
population <- d[set!="NS",.(tested=.N,one_flank=sum(span>=flank),
                             equal_span=sum(span==span_min),included=sum(eligible)),by=.(age,rule,set)]
print(population)
write_precise(population,file.path(out,"pileup_population.tsv"))
write_precise(d,file.path(out,"pileup_candidates.tsv.gz"))
cat("Saved the span-restricted positions and all rejected candidates in",out,"\n")
