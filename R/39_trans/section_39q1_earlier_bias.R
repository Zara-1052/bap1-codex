# 39_trans/section_39q1_earlier_bias.R
# What did the first trans significance test do when it rejected both biases?
# Unit  an observed pixel in the original unthinned 100 kb map
# Inputs  39p2 merged Coolers, 39p3 endpoint and anchor counts, 39p4 cis models
# Outputs  39_trans/tables/raw_fit/{id}_{candidates,counts,cis,tests}.tsv.gz
# Working directory  research/R. Rscript 39_trans/section_39q1_earlier_bias.R

source("39_trans/maps.R")
source("39_trans/distance_model.R")
source("39_trans/significance.R")
folder <- file.path(out,"raw_fit")
dir.create(folder,showWarnings = FALSE)
families <- fread(file.path(out,"possible_pairs.tsv"))[version == "raw"]
curves <- readRDS(file.path(out,"fit_curves.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39q1.1  Two rejected endpoints have product +1 -------------------------
# Each valid inverse ICE bias exceeded the upper bound of two. FitHiC
# replaced it with minus one. A missing ICE weight was written as one.
# The cis branch rejects either negative value. Trans multiplies them.
example <- readRDS(file.path(out,"prepared/adult_ctrl.rds"))
print(example$bins[autosome == TRUE, .N, by = .(finite,old_bias)])
print(example$pixels[revised == TRUE][1:5])

# 39q1.2  Group identical trans tests by count and endpoint status --------
# The same trans count has the same p-value when both endpoints are
# rejected or both have missing weights. Mixed signs yield a negative
# probability and an undefined test. Retain this class explicitly.
raw_frequencies <- function(b,path) {
    stopifnot(all(b[autosome == TRUE, old_bias == fifelse(finite,-1,1)]))
    file <- open_cooler(path)
    on.exit(file$close())
    chunks <- map_chunks(file)
    cis <- trans <- vector("list",nrow(chunks))
    for (i in seq_len(nrow(chunks))) {
        block <- pixel_chunk(file,chunks[i])
        l <- block$i
        r <- block$j
        keep <- b$autosome[l] & b$autosome[r]
        same <- b$chromosome[l] == b$chromosome[r]
        inter <- which(keep & !same)
        n <- block$count[inter]
        missing <- as.integer(!b$finite[l[inter]]) + as.integer(!b$finite[r[inter]])
        width <- max(c(0L,n))
        if (width > 0L) {
            freq <- tabulate(n + missing*width,3L*width)
            nonzero <- which(freq > 0L)
            trans[[i]] <- data.table(count = (nonzero - 1L) %% width + 1L,
                       missing = (nonzero - 1L) %/% width, multiplicity = freq[nonzero])
        }
        index <- which(keep & same & !b$finite[l] & !b$finite[r])
        cis[[i]] <- data.table(c1 = b$chrom[l[index]],m1 = b$mid[l[index]],c2 = b$chrom[r[index]],
                m2 = b$mid[r[index]], n = block$count[index])
    }
    list(trans = rbindlist(trans)[,.(multiplicity = sum(multiplicity)),by = .(count,missing)],
         cis = rbindlist(cis))
}

# 39q1.3  Reconstruct the original and the rounded review calculations ----
recover_original <- function(name) {
    row <- samples[id == name]
    data <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    b <- data$bins
    sets <- families[id == name]
    depth <- data$summary$raw_count
    ninter <- sets$inter
    sizes <- raw_frequencies(b,row$path)
    trans <- sizes$trans
    stopifnot(sum(trans$multiplicity)==ninter, sum(as.numeric(trans$count)*trans$multiplicity)==depth)
    trans[, p := NA_real_]
    trans[missing != 1L,p := contact_tail(count,depth,1/ninter)]
    trans[, p_file := printed_tail(p)]

    # The old run actually tested cis contacts between bins missing
    # both weights. The review also approximated their curve from the
    # printed first-pass table. Save both for the direct comparison.
    cis <- sizes$cis
    fits <- curves[[paste0(name,"_raw")]]
    ncis <- data$distances[version == "raw",sum(contacts)]
    prior <- prior_at_distance(fits$source,cis$m2-cis$m1)
    approx <- prior_at_distance(fits$rounded,cis$m2-cis$m1)
    exact <- contact_tail(cis$n,ncis,prior)
    cis[, `:=`(p = printed_tail(exact),b1 = 1,b2 = 1,exp = printed_expected(ncis*prior),
               p_re = contact_tail(n,ncis,approx),exp_re = ncis*approx,p_full = exact)]
    freq <- c(trans$multiplicity,rep.int(1L,nrow(cis)))
    terms <- c(trans$p,cis$p_full)
    adjusted <- grouped_adjustment(terms,freq,sets$tests)
    published <- grouped_adjustment(c(trans$p_file,cis$p),freq,sets$tests)
    k <- seq_len(nrow(trans))
    trans[, `:=`(q = adjusted[k],q_file = printed_tail(adjusted[k]),
               q_asrun_re = published[k],
               q_single = grouped_adjustment(terms,freq,sets$once)[k],
               q_finite = grouped_adjustment(p,multiplicity*(missing == 0L),sets$tests))]
    cis[, q := printed_tail(adjusted[-k])]

    # 39q1.4  Only now apply each of the two historical anchor rules ------
    all <- candidate_pixels(data)
    left <- all$bin1+1L
    right <- all$bin2+1L
    all[, `:=`(bias1_file = b$old_bias[left],bias2_file = b$old_bias[right],
                missing = as.integer(!b$finite[left])+as.integer(!b$finite[right]))]
    pairs <- trans[all,on = .(count,missing)]
    stopifnot(nrow(pairs)==nrow(all),!anyNA(pairs$multiplicity))
    pairs[, `:=`(initial_call = initial & is.finite(q_file) & q_file < .05,
             anchor_call = revised & is.finite(q_file) & q_file < .001,
             anchor_finite_only = revised & is.finite(q_finite) & q_finite < .001)]
    tests <- data.table(id = name,inter_pairs = ninter,inter_sum = depth,
            mixed = trans[missing == 1L,sum(multiplicity)],
            missing_both = trans[missing == 2L,sum(multiplicity)],
            measured = trans[is.finite(p),sum(multiplicity)],
            cis_valid = nrow(cis),cis_below_one = sum(cis$p<1),
            valid_trans = trans[missing == 0L,sum(multiplicity)],
            original = trans[which(q_file < .001),sum(multiplicity)],
            original_single = trans[which(q_single < .001),sum(multiplicity)],
            finite_only = trans[which(q_finite < .001),sum(multiplicity)],
            finite_minimum = trans[which(q_finite < .001),min(count)],
            initial = sum(pairs$initial_call),revised = sum(pairs$anchor_call),
            revised_once = pairs[which(revised & q_single < .001),.N],
            finite_calls = sum(pairs$anchor_finite_only),
            audit_001 = sum(freq[which(published < .001)]),
            audit_05 = sum(freq[which(published < .05)]))
    print(tests)
    for (item in c("counts","candidates","cis","tests")) {
        selected <- switch(item,counts = trans,candidates = pairs,cis = cis,tests = tests)
        write_precise(selected,file.path(folder,paste0(name,"_",item,".tsv.gz")))
    }
    cat("Saved",name,"original bias and both anchor rules in",folder,"\n")
    tests
}
ids <- chosen_maps()
checks <- parallel::mclapply(ids,recover_original,mc.cores = workers)
bad <- which(!vapply(checks,is.data.frame,TRUE))
if (length(bad)) stop("Incomplete map ",ids[bad[1L]]," ",checks[[bad[1L]]])
print(rbindlist(checks))
