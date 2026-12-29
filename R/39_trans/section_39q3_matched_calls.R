# 39_trans/section_39q3_matched_calls.R
# After matching depth and correcting bias, which trans pairs pass q < 0.001?
# Unit  one observed trans pixel and its global rank among tested pixels
# Inputs  39p3 matched-map records, original 100 kb maps, 39p4 distance models
# Outputs  39_trans/tables/matched/{id}_{effects,candidates,boundary}.tsv.gz
# Working directory  research/R. Rscript 39_trans/section_39q3_matched_calls.R

source("39_trans/maps.R")
source("39_trans/distance_model.R")
source("39_trans/matched_counts.R")
source("39_trans/significance.R")
source("39_trans/significance_ranks.R")
folder <- file.path(out,"matched")
dir.create(folder,showWarnings = FALSE)
families <- fread(file.path(out,"possible_pairs.tsv"))[version=="matched"]
curves <- readRDS(file.path(out,"fit_curves.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39q3.1  Inspect two contact probabilities on the same depth scale --------
# The trans baseline is one divided by the observed number of nonzero
# trans pairs. The total contact count is the binomial number of trials.
example <- readRDS(file.path(out,"prepared/adult_ctrl.rds"))
example_pixels <- candidate_pixels(example)[retained == TRUE & revised == TRUE]
two <- example_pixels[c(1L,which.max(thinned))]
two[, probability := (1/example$summary$inter_pairs) *
                       (example$bins$matched_bias_written[bin1+1L] * example$bins$matched_bias_written[bin2+1L])]
two[, `:=`(p = contact_tail(thinned,example$summary$inter_sum,probability),
          p_R = pbinom(thinned-1,example$summary$inter_sum,probability,lower.tail = FALSE))]
print(two[,.(chr1,mid1,chr2,mid2,count,thinned,probability,p,p_R)])

# 39q3.2  Regenerate the global rank distribution in the order of the map -
# Validate each draw against 39p3 before using its probabilities. No
# anchor label influences the probability model or adjustment family.
matched_distribution <- function(data,row,fit) {
    b <- data$bins
    summary <- data$summary
    file <- open_cooler(row$path)
    on.exit(file$close())
    draw <- contact_draw(summary$thin_frac)
    chunks <- data$chunks
    depth <- summary$inter_sum
    rate <- 1/summary$inter_pairs
    total_cis <- summary$intra_sum
    trans_screen <- tail_screen(depth,.18)
    cis_screen <- tail_screen(total_cis,.18,maximum=500L)
    trans <- cis <- counted <- vector("list",nrow(chunks))
    for (i in seq_len(nrow(chunks))) {
        block <- pixel_chunk(file,chunks[i])
        sampled <- draw(block$count)
        use <- b$kept[block$i] & b$kept[block$j] & sampled>0L
        l <- block$i[use]
        r <- block$j[use]
        n <- sampled[use]
        if (pixel_signatures(l,r,n)!=chunks$matched_hash[i]) stop("Count order changed in ",row$id," block ",i)
        different <- b$chromosome[l]!=b$chromosome[r]
        product <- b$matched_bias_written[l]*b$matched_bias_written[r]
        trans[[i]] <- small_tails(n[different],depth,rate*product[different],trans_screen)
        same <- which(!different)
        distance <- b$mid[r[same]]-b$mid[l[same]]
        prior <- prior_at_distance(fit$source,distance)*product[same]
        direct <- prior_at_distance(fit$enumerated,distance)*product[same]
        cis[[i]] <- small_tails(n[same],total_cis,prior,cis_screen)
        counted[[i]] <- small_tails(n[same],total_cis,direct,cis_screen)
        if (i %% 20L == 0L) cat(row$id,"through",i,"of",nrow(chunks),"blocks\n")
    }
    list(trans=unlist(trans),cis=unlist(cis),counted=unlist(counted))
}

# 39q3.3  Separate the repeated count from the distance approximation -----
# All five versions use exactly the same trans observations and bias.
# First remove the double addition alone. Then replace n minus lag by
# the actual number of cis pairs, with and without an updated spline.
# Restricting the family to trans is a different scientific choice.
fit_matched <- function(name) {
    row <- samples[id == name]
    data <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    b <- data$bins
    strength <- families[id == name]
    fit <- curves[[paste0(name,"_matched")]]
    distribution <- matched_distribution(data,row,fit)
    pixels <- candidate_pixels(data)[revised == TRUE & retained == TRUE]
    depth <- data$summary$inter_sum
    pixels[, `:=`(bias1 = b$matched_bias_written[bin1+1L],bias2 = b$matched_bias_written[bin2+1L])]
    pixels[, probability := (1/strength$inter)*(bias1*bias2)]
    pixels[, `:=`(p = contact_tail(thinned,depth,probability), expected = depth*probability)]
    definitions <- data.table(policy = c("installed","single","unordered","actual_grid","trans_only"),
       family = c(strength$tests,strength$once,strength$enumerated,strength$enumerated,strength$inter),
       curve = c("cis","cis","cis","counted","none"))
    effects <- list()
    for (i in seq_len(nrow(definitions))) {
        policy <- definitions$policy[i]
        cis <- if (definitions$curve[i]=="none") numeric() else distribution[[definitions$curve[i]]]
        test <- ordered_adjustment(distribution$trans,cis,definitions$family[i],pixels$p)
        # The lab screened q from a seven-significant-digit text file.
        # Preserve any distinction from the unrounded threshold.
        label <- printed_tail(test$q)
        set(pixels,j=paste0("q_",policy),value=test$q)
        set(pixels,j=paste0("called_",policy),value=label<.001)
        effects[[policy]] <- data.table(id=name,policy,tests=definitions$family[i],through=test$sorted_max,
            evaluated=test$prefix,genome_trans=test$inter,genome_cis=test$total-test$inter,
            last_p=test$last_p,first_fail=test$first_fail,anchors=nrow(pixels),
            called=sum(label<.001),added=sum(label<.001 & !pixels$called_installed),
            lost=sum(label>=.001 & pixels$called_installed),
            display_switch=sum((label<.001)!=(test$q<.001)))
    }
    effects <- rbindlist(effects)
    print(effects)
    margins <- pixels[order(abs(q_installed-.001))][1:10]
    for (item in c("effects","candidates","boundary")) {
        d <- switch(item,effects=effects,candidates=pixels,boundary=margins)
        write_precise(d,file.path(folder,paste0(name,"_",item,".tsv.gz")))
    }
    cat("Saved",name,"at all five adjustment definitions in",folder,"\n")
    effects
}
ids <- chosen_maps()
result <- parallel::mclapply(ids,fit_matched,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.data.frame,TRUE))
if (length(bad)) stop("Unfinished map ",ids[bad[1L]]," ",result[[bad[1L]]])
print(rbindlist(result))
