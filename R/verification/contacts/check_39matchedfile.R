# Compare all revised significance files in their stored order. Every
# count and bias is discrete at its input precision. Expected contacts
# use six decimals, and p and q labels have seven significant digits.
# The alternate R tail is allowed the source's 1e-5 relative error for
# printed probabilities. Regenerate exact lower-tail ranks using bdtrc.
source("verification/contacts/trans_checks.R")
source("verification/contacts/significance_stream.R")
source("39_trans/matched_counts.R")
source("39_trans/significance.R")
source("39_trans/distance_model.R")
curves <- readRDS(file.path(out,"fit_curves.rds"))
families <- fread(file.path(out,"possible_pairs.tsv"))[version == "matched"]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# First complete the count and p comparison per chunk. Preserve only
# unrounded lower-tail values for the separate global ranking pass.
check_file <- function(name) {
    data <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    b <- data$bins
    summary <- data$summary
    family <- families[id==name]
    prior <- curves[[paste0(name,"_matched")]]$source
    chunks <- data$chunks
    stream <- significance_stream(run_files(name,"matched")$calls,b)
    on.exit(stream$close())
    rows <- low <- vector("list",nrow(chunks))
    base <- 1/family$inter
    for (i in seq_len(nrow(chunks))) {
        group <- chunks[i]
        if (!group$matched_pairs) next
        y <- stream$pull(group$matched_pairs)
        if (pixel_signatures(y$i,y$j,y$count)!=group$matched_hash) stop("Pixel mismatch in ",name," at ",i)
        # Arrow and R can choose adjacent doubles for the same six-place
        # decimal. The source wrote integer millionths. Compare the exact
        # text precision and retain the binary discrepancy separately.
        left <- b$matched_bias_written[y$i]
        right <- b$matched_bias_written[y$j]
        bias_error <- max(abs(y$left-left),abs(y$right-right))
        stopifnot(all(b$kept[y$i]),all(b$kept[y$j]),
                  all(round(y$left*1e6)==round(left*1e6)),
                  all(round(y$right*1e6)==round(right*1e6)))
        trans <- b$chrom[y$i]!=b$chrom[y$j]
        stopifnot(sum(trans)==group$matched_trans,sum(y$count[trans])==group$matched_count)
        own <- which(!trans)
        distance <- b$mid[y$j[own]]-b$mid[y$i[own]]
        term <- rep(base,nrow(y))
        term[own] <- prior_at_distance(prior,distance)
        expected <- term*(left*right)
        total <- ifelse(trans,summary$inter_sum,summary$intra_sum)
        estimate <- expected*total
        native <- pbinom(y$count-1L,total,expected,lower.tail=FALSE)
        # At large counts, underflow depends on the distribution
        # implementation. Compare the release routine at every lower
        # tail used in ranking, including every exact zero.
        use <- native<.2
        p <- native
        for (side in c(TRUE,FALSE)) {
            k <- which(use & trans==side)
            if (length(k)) p[k] <- contact_tail(y$count[k],total[k[1L]],expected[k])
        }
        if (anyNA(y$p) || anyNA(y$q) || anyNA(p)) stop("Unexpected missing test in ",name," at ",i)
        relative <- abs(p/y$p-1)
        relative[y$p==0 & p==0] <- 0
        expected_error <- abs(estimate-y$expected)
        fail <- which((p==0)!=(y$p==0) | relative>1e-5 |
                 expected_error>5.001e-7 | (!use & y$q!=1))
        if (length(fail)) {
            first <- head(fail)
            print(cbind(y[first],p_re=p[first],exp_re=estimate[first],relative=relative[first]))
            stop("Unmatched revised labels ",name," block ",i)
        }
        rows[[i]] <- data.table(id=name,chunk=i,n=nrow(y),trans=sum(trans),ranked=sum(use),
                calls=sum(y$q<.001),trans_call=sum(trans & y$q<.001),p_error=max(relative),
                bias_error=bias_error,expected_error=max(expected_error),p_zero=sum(y$p==0),
                native_positive_at_zero=sum(native>0 & y$p==0),
                native_zero_at_positive=sum(native==0 & y$p>0))
        low[[i]] <- data.table(p=p[use],q=y$q[use],row=which(use))
        if (i%%10L==0L) cat(name,"matched through",i,"blocks\n")
    }
    stopifnot(stream$finish())
    observed <- rbindlist(rows)
    write_precise(observed,file.path("verification/contacts",paste0("39matchedfile_",name,".tsv")))
    small <- rbindlist(low,idcol = "chunk")
    low <- NULL
    setorder(small,p)
    # Compare every q at its sorted rank. The cumulative maximum stays
    # at 1 after the last evaluated rank. Every larger p has already
    # passed the q = 1 condition above.
    sorted <- cummax(pmin(1,small$p*family$tests/seq_len(nrow(small))))
    stopifnot(tail(sorted,1L)==1)
    ratio <- abs(sorted/small$q-1)
    ratio[small$q==0 & sorted==0] <- 0
    failures <- which((sorted==0)!=(small$q==0) | ratio>5.001e-7 |
                      (sorted<.001)!=(small$q<.001))
    if (length(failures)) {
        first <- head(failures)
        print(cbind(small[first],computed=sorted[first],relative=ratio[first]))
        stop("Unmatched ranked q ",name)
    }
    record <- fread(file.path(out,"matched",paste0(name,"_effects.tsv.gz")))[policy=="installed"]
    checked <- observed[,.(id=name,rows=sum(n),trans=sum(trans),q_ranked=sum(ranked),
               q_saturated=sum(n)-sum(ranked), trans_calls=sum(trans_call),cis_calls=sum(calls)-sum(trans_call),
               p_error=max(p_error),expected_error=max(expected_error),q_error=max(ratio),
               failures=length(failures), p_zero=sum(p_zero),
               native_positive_at_zero=sum(native_positive_at_zero),
               native_zero_at_positive=sum(native_zero_at_positive))]
    stopifnot(checked$trans_calls==record$genome_trans,checked$cis_calls==record$genome_cis)
    print(checked)
    write_precise(checked,file.path("verification/contacts",paste0("39matchedrank_",name,".tsv")))
    cat("Saved",name,"all matched significance records\n")
    TRUE
}
ids <- chosen_maps()
result <- parallel::mclapply(ids,check_file,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(ids)) if (!isTRUE(result[[i]])) stop("Failed map ",ids[i]," ",result[[i]])
