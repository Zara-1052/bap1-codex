# 31_panels/historical/section_31o3_domain_replay.R
# Do the inferred earlier domains reproduce the October RNA and loop contrasts?
# Unit is a query interval and its overlap with a masked target population.
# Inputs are the 31o2 domains, 31b mask and October non-TAD BEDs.
# Outputs in 31_panels/historical/reconstructed include target_hits.tsv.gz,
# query_counts.tsv, overlap_tests.tsv and replacement_effects.tsv.
# Working directory is research/R
# Rscript 31_panels/historical/section_31o3_domain_replay.R
#
# Historical only. The 20% coverage rule is an inference. This calculation
# uses neither the supplied counts in 31o nor the replaced October TAD BEDs.

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
out <- "31_panels/historical/reconstructed"
october <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs",
                     "261026_loops_diffhic3x3/beds")
domains <- fread(file.path(out,"domains.tsv.gz"))
regions <- readRDS("31_panels/tables/panel_regions.rds")
mask <- regions$mask
tad <- c("TAD_up","TAD_down","TAD_invariant")
compartment <- c("A_cmpt","B_cmpt","PC1_up","PC1_down")
loop <- c("loops_up","loops_down","loops_invariant")
n_draw <- 1000000L
seed <- 42L

# 1. Remove a whole historical interval if any part touched the mask.
# For the later comparison keep each entire domain on chromosomes 1–19.
# Holding non-TAD inputs fixed isolates the domain replacement.
domains[,target:=paste0("TAD_",category)]
legacy <- setNames(lapply(tad,function(x) domains[target==x & used==TRUE, ..bed_key]),tad)
updated <- copy(regions$tads)
updated[,target:=fcase(up,"TAD_up",down,"TAD_down",default="TAD_invariant")]
whole <- setNames(lapply(tad,function(x) updated[target==x, ..bed_key]),tad)
load_intervals <- function(id) {
    stopifnot(!startsWith(id,"TAD_"))
    unmasked(read_autosomes(file.path(october,paste0(id,".bed"))),mask)
}
families <- list(
    Fig1_DEG_in_structure=list(query=c("DEG_up","DEG_down"),target=c(compartment,tad,loop),all="DEG_all"),
    Fig1_loop_in_cmpt=list(query=loop,target=compartment,all="loops_all"),
    Fig1_loop_in_tad=list(query=loop,target=tad,all="loops_all"),
    Fig1_P13_loop_in_cmpt=list(query=sub("loops_","loops_P13_",loop),
                          target=paste0(compartment,"_P13"),all="loops_P13_all"))
required <- setdiff(unique(unlist(families,use.names=FALSE)),tad)
beds <- setNames(lapply(required,load_intervals),required)

# 2. An RNA interval counts once if it touches at least one domain.
# The universe is read separately because the original loop sets were
# merged independently and a query can have different boundaries.
example <- beds$DEG_up
example_domains <- legacy$TAD_up
h <- findOverlaps(as_ranges(example),as_ranges(example_domains))
print(example[queryHits(h)[1L]])
print(example_domains[subjectHits(h)[1L]])
cat(uniqueN(queryHits(h)),"RNA increases overlap a domain increase across",length(h),"hits\n")
membership <- function(name,comparison) {
    query <- copy(beds[[name]])
    query[,input:=name]
    query[,rank:=.I]
    for(target in tad) {
        matches <- findOverlaps(as_ranges(query),as_ranges(comparison[[target]]))
        count <- tabulate(queryHits(matches),nbins=nrow(query))
        set(query,j=target,value=count)
    }
    query
}
ids <- c("DEG_all","DEG_up","DEG_down","loops_all",loop)
assignments <- rbindlist(list(earlier=rbindlist(lapply(ids,membership,comparison=legacy)),
                             whole=rbindlist(lapply(ids,membership,comparison=whole))),idcol="version")
write_precise(assignments,file.path(out,"target_hits.tsv.gz"))
terms <- melt(assignments,id.vars=c("version","input","rank"),measure.vars=tad,
                variable.name="target",value.name="domains",variable.factor=FALSE)
query_counts <- terms[,.(eligible=.N,hit=sum(domains>0L),multiple=sum(domains>1L)),
                     by=.(version,input,target)]
print(query_counts[input=="DEG_up"])
write_precise(query_counts,file.path(out,"query_counts.tsv"))

# 3. Start the original R stream at 42 for each family. The order of
# target labels determines the sequence of draws. A change in domain
# support can therefore change later null draws outside the TAD cells.
# Apply BH within the entire corresponding family, including non-TAD cells.
recount <- function(comparison) {
    inputs <- c(beds,comparison)
    one <- function(spec) test_label_family(inputs[spec$query],inputs[spec$target],
                                         inputs[[spec$all]],seed=seed,draws=n_draw)
    rbindlist(lapply(families,one),idcol="group")
}
before <- recount(legacy)
after <- recount(whole)
all_tests <- rbindlist(list(earlier=before,whole=after),idcol="version")
write_precise(all_tests,file.path(out,"overlap_tests.tsv"))
keys <- c("group","QuerySet","TargetSet")
stopifnot(!anyDuplicated(before,by=keys),!anyDuplicated(after,by=keys))
paired <- merge(before,after,by=keys,all=TRUE,suffixes=c("_earlier","_whole"))
stopifnot(nrow(paired)==nrow(before),!anyNA(paired$observed_earlier+paired$observed_whole))
paired[,domain:=TargetSet %in% tad]
paired[,direction_change:=direction_earlier!=direction_whole]
paired[,decision_change:=(padj_earlier<.05)!=(padj_whole<.05)]
effects <- paired[,.(group,QuerySet,TargetSet,domain,observed_earlier,observed_whole,
            log2OR_earlier,log2OR_whole,padj_earlier,padj_whole,direction_change,decision_change)]
print(effects[direction_change | decision_change])
write_precise(effects,file.path(out,"replacement_effects.tsv"))
cat(nrow(effects),"contrasts,",sum(effects$domain),"tested against domains, saved in",out,"\n")
