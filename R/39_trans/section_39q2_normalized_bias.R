# 39_trans/section_39q2_normalized_bias.R
# What changes when the same trans counts receive mean-one biases?
# Unit  an observed pair, then a genotype's set of significant anchor pairs
# Inputs  39p3 full map counts and 39q1 unscaled tests, 39p4 cis priors
# Outputs  39_trans/tables/normalized/{id}_{candidates,summary,variants,
#          finite_calls,eligibility,curves}.tsv.gz
# Working directory  research/R. Rscript 39_trans/section_39q2_normalized_bias.R

source("39_trans/maps.R")
source("39_trans/distance_model.R")
source("39_trans/significance.R")
source("39_trans/significance_ranks.R")
folder <- file.path(out,"normalized")
dir.create(folder,showWarnings = FALSE)
families <- fread(file.path(out,"possible_pairs.tsv"))[version=="raw"]
curves <- readRDS(file.path(out,"fit_curves.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
q_limit <- .001

# 39q2.1  Reconstruct the two versions of a normalized bias --------------
# The first review used the rounded inverse values in the saved bias
# file. It assigned p = 1 if either end failed the inclusive bounds.
# The independent review began with the unrounded Cooler weights. Two
# rejected, finite endpoints then get a product of +1. One rejected
# endpoint gets a negative product and contributes p = 1 to that review.
normalized_bins <- function(d) {
    b <- copy(d$bins)
    good <- b$finite & b$autosome
    raw <- b$raw_bias_written
    b[, written_norm := fifelse(good,raw/mean(raw[good]),NA_real_)]
    b[, in_bounds := finite & autosome & between(written_norm,.5,2)]
    b[, narrow := fifelse(kept,normalized,-1)]
    b[, wide := fifelse(finite & autosome & between(normalized,.1,10),normalized,-1)]
    b
}
example <- normalized_bins(readRDS(file.path(out,"prepared/adult_ctrl.rds")))
print(example[autosome == TRUE, .N,by = .(finite,in_bounds,kept,wide > 0)])
print(head(example[finite == TRUE & autosome == TRUE & kept == FALSE,
                   .(chrom,start,raw_bias_written,written_norm,normalized)]))

# 39q2.2  Derive the full adjustment ranks without selecting anchors ------
# The first review needs exact q values for all observed anchors. The
# second recorded calls only at q < 0.001, including a rank sensitivity
# that inserts up to 15 million hypothetical earlier tests. A screen at
# p = 0.003 leaves all possible hits even at this largest rank shift.
review_probabilities <- function(b, data, row, rounded_curve) {
    file <- open_cooler(row$path)
    on.exit(file$close())
    depth <- data$summary$raw_count
    base <- 1/data$summary$raw_trans
    cis_total <- data$distances[version=="raw",sum(contacts)]
    broad <- tail_screen(depth,.15)
    narrow <- tail_screen(depth,.003)
    short <- tail_screen(cis_total,.003,maximum = 500L)
    chunks <- map_chunks(file)
    audit <- standard <- wide <- intra <- eligibility <- vector("list",nrow(chunks))
    for (i in seq_len(nrow(chunks))) {
        pixels <- pixel_chunk(file,chunks[i])
        left <- pixels$i
        right <- pixels$j
        use <- b$autosome[left] & b$autosome[right] & b$finite[left] & b$finite[right]
        same <- b$chromosome[left] == b$chromosome[right]
        cross <- which(use & !same)
        a <- left[cross]
        z <- right[cross]
        n <- pixels$count[cross]
        valid <- b$in_bounds[a] & b$in_bounds[z]
        prob <- base * (b$written_norm[a[valid]]*b$written_norm[z[valid]])
        audit[[i]] <- small_tails(n[valid],depth,prob,broad)
        product <- b$narrow[a]*b$narrow[z]
        positive <- product>0
        standard[[i]] <- small_tails(n[positive],depth,base*product[positive],narrow)
        wider <- b$wide[a]*b$wide[z]
        if (row$age=="adult") {
            ok <- wider>0
            wide[[i]] <- small_tails(n[ok],depth,base*wider[ok],narrow)
        }
        own <- which(use & same & b$kept[left] & b$kept[right])
        u <- left[own]
        v <- right[own]
        prior <- prior_at_distance(rounded_curve,b$start[v]-b$start[u])
        intra[[i]] <- small_tails(pixels$count[own],cis_total,
                                  prior*(b$normalized[u]*b$normalized[v]),short)
        eligibility[[i]] <- data.table(chunk = i,n = length(n),audit = sum(valid),
              mixed = sum(product < 0),wider_mixed = sum(wider < 0),cis = length(own))
        if (i %% 20L == 0L) cat(row$id,"processed",i,"of",nrow(chunks),"blocks\n")
    }
    list(audit=unlist(audit),standard=unlist(standard),wide=unlist(wide),
         intra=unlist(intra),eligibility = rbindlist(eligibility))
}

# 39q2.3  Restore each candidate's probability and compare the universes -
fit_review <- function(name) {
    d <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    b <- normalized_bins(d)
    f <- families[id==name]
    row <- samples[id==name]
    rate <- 1/d$summary$raw_trans
    depth <- d$summary$raw_count
    raw <- file.path(out,"raw_fit")
    restored <- fread(file.path(raw,paste0(name,"_candidates.tsv.gz")))[revised == TRUE]
    initial <- fread(file.path(raw,paste0(name,"_tests.tsv.gz")))
    old_cis <- fread(file.path(raw,paste0(name,"_cis.tsv.gz")))[p<1,p]
    fit <- curves[[paste0(name,"_raw")]]
    distribution <- review_probabilities(b,d,row,fit$rounded)
    stopifnot(sum(distribution$eligibility$n) == initial$valid_trans)
    left <- restored$bin1+1L
    right <- restored$bin2+1L
    restored[, `:=`(bnorm1 = b$written_norm[left],bnorm2 = b$written_norm[right],p_corr = 1)]
    eligible <- which(b$in_bounds[left] & b$in_bounds[right])
    restored[eligible,p_corr := contact_tail(count,depth,rate*(bnorm1*bnorm2))]
    joint <- ordered_adjustment(distribution$audit,old_cis,f$tests,restored$p_corr)
    alone <- ordered_adjustment(distribution$audit,numeric(),f$inter,restored$p_corr)
    no_duplicate <- ordered_adjustment(distribution$audit,old_cis,f$once,restored$p_corr)
    restored[, `:=`(q_corr_all = joint$q,q_corr_inter = alone$q,q_corr_once = no_duplicate$q)]
    summary <- data.table(tp=row$age,cond=row$group,
        `anchor_sig_corr_all_q<1e-3`=sum(joint$q<q_limit),
        `anchor_sig_corr_inter_q<1e-3`=sum(alone$q<q_limit),
        anchor_both_file_and_corr_all=sum(restored$anchor_call & joint$q<q_limit),
        `genome_sig_corr_q<1e-3`=joint$total, `genome_sig_corr_q<0.05`=joint$total05,
        genome_trans = joint$inter, genome_cis = joint$total-joint$inter,
        once = sum(no_duplicate$q<q_limit))
    print(summary)

    # 39q2.4  Probe the ranks added by cis tests --------------------------
    # The tabulated first-pass curve has rounded probabilities. Keep
    # this sensitivity distinct from the later full precision fit.
    shifts <- if (name=="adult_ctrl") c(0,100000,1000000,5000000,15000000) else 0
    definitions <- if (row$age=="adult") c("standard","wide") else "standard"
    variants <- calls <- list()
    for (policy in definitions) {
        values <- if (policy=="standard") b$narrow else b$wide
        product <- values[left]*values[right]
        positive <- product > 0 & b$finite[left] & b$finite[right]
        p <- rep(1,length(product))
        p[positive] <- contact_tail(restored$count[positive],depth,rate*product[positive])
        label <- if (policy=="standard") "[0.5,2.0]" else "[0.1,10.0]"
        ref <- restored$anchor_finite_only
        for (shift in shifts) {
            adjusted <- ordered_adjustment(distribution[[policy]],numeric(),f$tests,p,offset=shift,through=.001)
            hit <- adjusted$q<q_limit
            slot <- paste(policy,shift,sep="_")
            calls[[slot]] <- hit
            variants[[slot]] <- data.table(tp=row$age,cond=row$group,model="normalized_bias",bounds=label,
                    K=shift,genome_inter_calls=adjusted$inter,anchor_calls=sum(hit),lab_anchor_calls=initial$revised,
                    anchor_retained=sum(hit & ref),anchor_new=sum(hit & !ref),
                    bins_out_of_bounds=sum(b$finite & b$autosome & values<0),
                    mixed_sign_pairs_set_p1=if (policy=="standard") sum(distribution$eligibility$mixed) else
                                               sum(distribution$eligibility$wider_mixed))
            if (policy=="standard" && shift==0) {
                threshold <- adjusted$threshold
                original <- restored[ref==TRUE,.(b1=bin1,b2=bin2,count,p_asrun=p)]
                original[, `:=`(bias_prod=product[ref],p_norm=p[ref],lost=!hit[ref])]
                with_cis <- ordered_adjustment(distribution$standard,distribution$intra,f$tests,p,through=.001)
                both <- with_cis$q<q_limit
                calls$plus_cis <- both
                variants$plus_cis <- data.table(tp=row$age,cond=row$group,
                     model="normalized_bias_plus_intra_spline",bounds="[0.5,2]",K=-1,
                     genome_inter_calls=with_cis$inter,anchor_calls=sum(both),lab_anchor_calls=initial$revised,
                     anchor_retained=sum(both&ref),anchor_new=sum(both&!ref),
                     intra_below_inter_threshold=sum(distribution$intra<threshold))
            }
        }
    }
    decisions <- cbind(restored[,.(bin1,bin2)],as.data.table(calls))
    variants <- rbindlist(variants,fill=TRUE)
    print(variants)
    for (item in c("candidates","summary","variants","finite_calls","eligibility","curves")) {
        value <- switch(item,candidates=restored,summary=summary,variants=variants,finite_calls=original,
                        eligibility=distribution$eligibility,curves=decisions)
        write_precise(value,file.path(folder,paste0(name,"_",item,".tsv.gz")))
    }
    cat("Saved",name,"normalized-bias sensitivities in",folder,"\n")
    summary
}
ids <- chosen_maps()
results <- parallel::mclapply(ids,fit_review,mc.cores=workers)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) stop("Unfinished map ",ids[bad[1L]]," ",results[[bad[1L]]])
print(rbindlist(results))
