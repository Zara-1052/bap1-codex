# Examine the exact pixels responsible for the largest finite tail
# discrepancy in each file and the one underflow difference in native R.
# The full-file checker has already verified both coordinates and counts.
source("verification/contacts/trans_checks.R")
source("39_trans/significance.R")
source("39_trans/matched_counts.R")
source("39_trans/distance_model.R")
fits <- readRDS(file.path(out,"fit_curves.rds"))
cases <- list()
for (name in samples$id) {
    d <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    detail <- fread(file.path("verification/contacts",paste0("39matchedfile_",name,".tsv")))
    blocks <- unique(c(detail$chunk[which.max(detail$p_error)],detail[native_positive_at_zero>0,chunk]))
    b <- d$bins
    n <- d$summary
    prior <- fits[[paste0(name,"_matched")]]$source
    file <- open_cooler(samples[id==name,path])
    draw <- contact_draw(n$thin_frac)
    for (step in seq_len(max(blocks))) {
        if (n$thin_frac==1 && !step %in% blocks) next
        chunk <- d$chunks[step]
        if (!step %in% blocks) {
            blank <- draw(as.integer(cooler_values(file[["pixels/count"]],chunk$start,chunk$end)))
            next
        }
        pixel <- pixel_chunk(file,chunk)
        sampled <- draw(pixel$count)
        selected <- which(sampled>0 & b$kept[pixel$i] & b$kept[pixel$j])
        i <- pixel$i[selected]
        j <- pixel$j[selected]
        count <- sampled[selected]
        stopifnot(pixel_signatures(i,j,count)==chunk$matched_hash)
        cis <- b$chrom[i]==b$chrom[j]
        pi <- rep(1/n$inter_pairs,length(i))
        pi[cis] <- prior_at_distance(prior,b$mid[j[cis]]-b$mid[i[cis]])
        pi <- pi*(b$matched_bias_written[i]*b$matched_bias_written[j])
        total <- ifelse(cis,n$intra_sum,n$inter_sum)
        native <- pbinom(count-1L,total,pi,lower.tail=FALSE)
        source <- numeric(length(i))
        for (same in c(TRUE,FALSE)) {
            k <- which(cis==same)
            source[k] <- contact_tail(count[k],total[k[1L]],pi[k])
        }
        printed <- printed_tail(source)
        ask <- ifelse(native<.2,source,native)
        relative <- abs(ask/printed-1)
        relative[ask==0 & printed==0] <- 0
        k <- unique(c(which.max(relative),which((native==0)!=(source==0))))
        case <- data.table(id=name,chunk=step,rank=k,
              a=b$chrom[i[k]],first=b$mid[i[k]],z=b$chrom[j[k]],second=b$mid[j[k]],
              count=count[k],total=total[k],pi=pi[k],native=native[k],source=source[k],printed=printed[k],
              discrepancy=relative[k],underflow=(source[k]==0)!=(native[k]==0))
        print(case)
        stopifnot(abs(max(case$discrepancy)-detail[chunk==step,p_error])<1e-12,
                  sum(case$underflow)==detail[chunk==step,native_positive_at_zero])
        cases[[length(cases)+1L]] <- case
    }
    file$close()
}
write_precise(rbindlist(cases),"verification/contacts/39tail_cases.tsv")
