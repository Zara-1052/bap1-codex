# 39_trans/section_39t5_mark_contrasts.R
# Why did the independent review recover a different absolute score?
# Unit  a 42 by 42 signal-rank grid and a high-versus-low contact ratio
# Inputs  39t3 O/E sums, 39t4 all-opportunity counts, 39t4b separation-three adjustments
# Outputs  39_trans/tables/saddle/{id}_{scores.tsv,matrix.rds,blocks.rds}
# Working directory  research/R. Rscript 39_trans/section_39t5_mark_contrasts.R

source("39_trans/saddle_inputs.R")
source("39_trans/saddle_pixels.R")
source("39_trans/saddle_opportunities.R")
source("39_trans/saddle_scores.R")
data <- readRDS(file.path(folder,"bins.rds"))

# 39t5.1  Restore the two contact orientations only after aggregation -----
# Each measured upper-triangle pixel contributes to both symmetric
# cells in the saddle. The high-by-low corner uses one orientation, so
# the reverse orientation is included once and high-high is counted twice.
evaluate_sample <- function(name) {
    observed <- readRDS(file.path(folder,paste0(name,"_contacts.rds")))
    possible <- readRDS(file.path(folder,paste0(name,"_opportunities.rds")))
    short <- readRDS(file.path(folder,paste0(name,"_lag3.rds")))
    # At lag three the lab retained the available positions of lag
    # one in the smoother's denominator. Apply the difference before
    # summing over classes or segments. All other included lags agree.
    for (id in names(short$changes)) {
        observed$observed[[id]][,,"shortcis",] <- observed$observed[[id]][,,"shortcis",]+short$changes[[id]]$matrix
        observed$by_segment[[id]][,,,"shortcis"] <- observed$by_segment[[id]][,,,"shortcis"]+short$changes[[id]]$blocks
    }
    record <- samples[id==name]
    score <- grid <- blocks <- list()
    for (mark in marks) for (partition in c("fixedctrl","own")) {
        id <- positions_for_mark(mark,partition,record$group)
        contact <- observed$observed[[id]]
        counts <- possible[[id]]
        for (regime in regimes) for (rule in names(mask_indices)) {
            x <- collapse_status(contact[2:43,2:43,regime,],mask_indices[[rule]])
            x <- x+t(x)
            n <- counts$full[[rule]][[regime]]
            key <- paste(mark,regime,partition,rule,sep="_")
            grid[[key]] <- list(total=x,possible=n,mean=x/n)
            for (width in c(4L,8L)) {
                result <- matrix_score(x,n,width)
                description <- data.table(timepoint=record$age,cond=record$group,
                                  mark,partition,regime,mask=rule,width)
                score[[length(score)+1L]] <- cbind(description,result)

                # 39t5.2  Recover the 20 Mb block contributions -----------
                if (rule=="lab") {
                    component <- block_arrays(observed$by_segment[[id]],counts$segment,width,regime)
                    repeated <- weight_scores(component,matrix(1,nrow=1L,ncol=nrow(component$high)))
                    if (abs(repeated-result$score)>1e-9) stop("Block mismatch in ",name," ",key)
                    blocks[[paste(mark,regime,partition,width,sep="_")]] <- component
                }

                # 39t5.3  Keep the raw-distance sensitivity in the review -
                if (rule=="review" && regime=="longcis") {
                    subset <- if (width==4L) 1L else c(1L,3L)
                    terms <- observed$raw_far[[id]]
                    count <- counts$raw[[as.character(width)]]
                    raw <- corner_estimate(2*sum(terms[subset]),2*sum(count$hh),
                                          sum(terms[subset+1L]),sum(count$hl))
                    description[,regime:="longcis_unsmoothed"]
                    score[[length(score)+1L]] <- cbind(description,raw)
                }
            }
        }
    }
    results <- rbindlist(score)
    print(results[mark=="K119ub" & width==4L & partition=="fixedctrl",
          .(timepoint,cond,mask,regime,high,cross,score)])
    write_precise(results,file.path(folder,paste0(name,"_scores.tsv")))
    saveRDS(grid,file.path(folder,paste0(name,"_matrix.rds")))
    saveRDS(blocks,file.path(folder,paste0(name,"_blocks.rds")))
    cat("Saved",name,"original and alternate mark comparisons in",folder,"\n")
    invisible(NULL)
}
for (name in chosen_maps()) evaluate_sample(name)
