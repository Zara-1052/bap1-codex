# 31_panels/historical/section_31o4_july_labels.R
# Which July comparisons used the earlier TAD population?
# Unit is one labelled set of intervals against a genomic target.
# Inputs are 31o2, the original July BEDs including the pre-diffhic loops,
# and the 31b mask. Output under 31_panels/historical/reconstructed
# includes july_inputs.tsv, july_counts.tsv, july_tests.tsv and july_display.tsv.
# Working directory is research/R
# Rscript 31_panels/historical/section_31o4_july_labels.R
#
# Historical. The original capped query size within the null, merged
# the TAD universe, and lost two expected counts to integer overflow.
# Reproduce those operations explicitly here. Corrections follow in 31o5.
source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "31_panels/historical/reconstructed"
base <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs",
                  "260720_Fig1_HM_in_structure/beds")
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
domains <- fread(file.path(out,"domains.tsv.gz"))
tad <- c("TAD_up","TAD_down","TAD_invariant")
compartment <- c("A_cmpt","B_cmpt","PC1_up","PC1_down")
loop <- c("loops_up","loops_down","loops_invariant")
marks <- c("K27me3","K27ac","K119ub","ATAC")
seed <- 42L
draws <- 1000000L
limit <- 10
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 1. In July each mark used its own tested intervals. Preserve the
# invariant queries too, even if a later figure reports only two directions.
families <- list()
for(mark in marks) {
    label <- paste0("Fig1_",mark,"_in_cmpt_tad")
    families[[label]] <- list(query=paste0(mark,c("_up","_down","_invariant")),
                  target=c(compartment,tad),all=paste0(mark,"_all"))
}
families$Fig1_DEG_in_structure <- list(query=c("DEG_up","DEG_down"),
                target=c(compartment,tad,loop),all="DEG_all")
families$Fig1_TAD_in_cmpt <- list(query=tad,target=compartment,all="TAD_all")
families$Fig1_loop_in_cmpt <- list(query=loop,target=compartment,all="loops_all")
families$Fig1_loop_in_tad <- list(query=loop,target=tad,all="loops_all")
# P13 here labels Hi-C. The histone measurements are from P12.
for(mark in marks[1:3]) {
    label <- paste0("Fig1_P13_",mark,"_in_cmpt")
    families[[label]] <- list(query=paste0(mark,c("_P13_up","_P13_down")),
              target=paste0(compartment,"_P13"),all=paste0(mark,"_P13_all"))
}
stage <- function(label) {
    if(label=="TAD_all") return(fread(file.path(out,"merged.tsv")))
    if(label %in% tad) return(domains[keep==TRUE & category==sub("^TAD_","",label),..bed_key])
    folder <- if(startsWith(label,"loops_")) file.path(base,"_old_loops_pre_diffhic") else base
    read_autosomes(file.path(folder,paste0(label,".bed")))
}
required <- unique(unlist(families,use.names=FALSE))
before <- setNames(lapply(required,stage),required)
eligible <- lapply(before,unmasked,mask=mask)
summary <- rbindlist(lapply(required,function(name) {
    a <- before[[name]]
    b <- eligible[[name]]
    data.table(set=name,n=nrow(a),bp=sum(a$end-a$start),used=nrow(b),after_bp=sum(b$end-b$start))
}))
print(summary[startsWith(set,"TAD_")])
write_precise(summary,file.path(out,"july_inputs.tsv"))

# 2. Count the unmodified query once per target. Its rows may not
# coincide with the merged background entries. Clipping the requested
# sample size after counting overlaps cannot fix that incompatibility.
count_family <- function(spec) {
    universe <- eligible[[spec$all]]
    records <- list()
    for(target in spec$target) {
        reference <- eligible[[target]]
        K <- sum(hits(universe,reference))
        for(query in spec$query) {
            selected <- eligible[[query]]
            records[[paste(query,target)]] <- data.table(QuerySet=query,TargetSet=target,
                original_query=nrow(selected),n_query=min(nrow(selected),nrow(universe)),
                n_universe=nrow(universe),n_target_in_universe=K,observed=sum(hits(selected,reference)))
        }
    }
    cells <- rbindlist(records)
    cells[order(match(QuerySet,spec$query),match(TargetSet,spec$target))]
}
groups <- parallel::mclapply(families,count_family,mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(groups,is.data.frame,TRUE)))
counts <- rbindlist(groups,idcol="group")
counts[,capped:=original_query!=n_query]
counts[,other_hits:=n_target_in_universe-observed]
counts[,other_misses:=n_universe-n_query-other_hits]
counts[,impossible:=other_hits<0 | other_misses<0]
print(counts[capped==TRUE])
write_precise(counts,file.path(out,"july_counts.tsv"))

# 3. Use R's default 32-bit integer multiplication as in the original
# expression k * K / N, retaining overflow and invalid odds as missing.
# The underlying simulations and BH adjustment do not use this product.
cap_value <- function(x) pmax(-limit,pmin(limit,x))
early_family <- function(x) {
    set.seed(seed)
    rows <- list()
    for(i in seq_len(nrow(x))) {
        cell <- x[i]
        k <- cell$n_query
        N <- cell$n_universe
        K <- cell$n_target_in_universe
        observed <- cell$observed
        random <- rhyper(draws,K,N-K,k)
        mean_null <- mean(random)
        sigma <- sd(random)
        tail <- min(sum(random>=observed),sum(random<=observed))
        expected <- k*K/N
        odds <- (observed+.5)*(cell$other_misses+.5)/((k-observed+.5)*(cell$other_hits+.5))
        rows[[i]] <- data.table(expected,
           log2FE=if(observed==0L) -limit else cap_value(log2(observed/expected)),
           log2OR=cap_value(log2(odds)),
           z=if(sigma>0) (observed-mean_null)/sigma else 0,
           p_perm=min(1,(2*tail+1)/(draws+1)),null_mean=mean_null,
           direction=ifelse(observed>=expected,"enriched","depleted"))
    }
    result <- cbind(x,rbindlist(rows))
    result[,padj:=p.adjust(p_perm,"BH")]
    result
}
# Only independent families can run concurrently. Each one resets its
# own stream and preserves the nested order within the family.
fits <- parallel::mclapply(names(families),function(key) early_family(counts[group==key]),
    mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(fits,is.data.frame,TRUE)))
tests <- rbindlist(fits)
print(tests[is.na(expected) | is.na(log2OR)])
write_precise(tests,file.path(out,"july_tests.tsv"))
display <- tests[,.(group,QuerySet,TargetSet,n_query,n_universe,n_target_in_universe,
             observed,expected=round(expected,2),log2FE=round(log2FE,4),log2OR=round(log2OR,4),
             z=round(z,3),p_perm,null_mean=round(null_mean,2),direction,padj)]
write_precise(display,file.path(out,"july_display.tsv"))
cat(nrow(display),"historical tests across",length(families),"families in",out,"\n")
