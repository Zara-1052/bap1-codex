# Rscript verification/contacts/check_31o6.R
# Recount by sorted endpoints against the December domain BEDs,
# using the independent July files. Membership and decisions exact,
# log odds within 1e-12 for the order of the four logarithms.
source("verification/contacts/compare.R")
runs <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs")
july <- file.path(runs,"260720_Fig1_HM_in_structure/beds")
december <- file.path(runs,"261206_TAD_chr1chr2_fix/beds")
out <- "31_panels/historical/reconstructed"
fields <- c("chrom","start","end")
read_bed <- function(file) fread(file,header=FALSE,select=1:3,col.names=fields)
mask <- read_bed(file.path(Sys.getenv("LAB_RS","/data2/rs_256"),
                        "hic/cool/paper/reference/masks/mm10_permutation_mask.bed"))
any_hit <- function(query,target) {
    answer <- logical(nrow(query))
    for(ch in unique(query$chrom)) {
        i <- which(query$chrom==ch)
        t <- target[chrom==ch]
        hits <- findInterval(query$end[i]-1L,sort(t$start))-findInterval(query$start[i],sort(t$end))
        answer[i] <- hits>0L
    }
    answer
}
new_hits <- fread(file.path(out,"july_target_hits.tsv"))
tests <- fread(file.path(out,"target_effects.tsv"))
stopifnot(nrow(tests)==113L,sum(tests$domain)==51L)
reference <- rbindlist(lapply(unique(new_hits$input),function(label) {
    folder <- if(startsWith(label,"loops_")) file.path(july,"_old_loops_pre_diffhic") else july
    x <- read_bed(file.path(folder,paste0(label,".bed")))
    x <- x[!any_hit(x,mask)]
    rbindlist(lapply(unique(new_hits$TargetSet),function(key) {
        y <- read_bed(file.path(december,paste0(key,".bed")))
        data.table(input=label,TargetSet=key,n=nrow(x),hit=sum(any_hit(x,y)))
    }))
}))
checks <- list()
checks$hits <- check_columns(new_hits,reference,"whole TAD target BED counts",keys=c("input","TargetSet"))
measured <- tests[domain==TRUE]
a <- reference[measured,on=.(input=QuerySet,TargetSet)]
query <- sub("_(up|down|invariant)$","_all",measured$QuerySet)
population <- reference[data.table(input=query,TargetSet=measured$TargetSet),on=.(input,TargetSet)]
obs <- a$hit
remaining <- population$hit-obs
absent <- population$n-a$n-remaining
odds <- log2(obs+.5)+log2(absent+.5)-log2(a$n-obs+.5)-log2(remaining+.5)
x <- data.table(n_query=a$n,n_universe=population$n,n_target_in_universe=population$hit,
                observed=obs,log2OR=odds)
checks$numbers <- check_columns(measured,x,"independent odds",tolerance=1e-12,
              exact=c("n_query","n_universe","n_target_in_universe","observed"))
# Independently accumulate adjusted tails in descending order.
bh <- function(p) {
    order <- order(p,decreasing=TRUE)
    result <- numeric(length(p))
    result[order] <- pmin(1,cummin(length(p)*p[order]/length(p):1L))
    result
}
tests[,adjusted:=bh(p_perm),by=group]
stopifnot(max(abs(tests$adjusted-tests$padj))<1e-14,
      all(tests$decision_change==((tests$adjusted<.05)!=(tests$original_q<.05))),
      all(tests$direction_change==(tests$direction!=tests$original_direction)))
events <- tests[decision_change | direction_change]
print(events[,.(QuerySet,TargetSet,original_odds,log2OR,original_q,padj,exact_adj)])
write_precise(events,"verification/contacts/31o6_changes.tsv")
stopifnot(all(events$TargetSet=="TAD_invariant"),
   all((events$exact_adj<.05)==(events$padj<.05)))
write_comparisons(checks,"31o6.tsv")
