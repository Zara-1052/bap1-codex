# 66_noncg/section_66j1_position_signal.R
# Is GST change concentrated near individual changing cytosines without peak selection?
# Unit  one shared position in a mouse pair or one complete adult evoC CpG
# Inputs  66d2 CH positions, 01b CpGs, 02b continuous tracks and two masks
# Outputs  66_noncg/position/{chr}.rds with support and weighted signal by lag
# Working directory  research/R. Rscript 66_noncg/section_66j1_position_signal.R
# BAP1_BINS points to the complete 02b directory on EC2.

suppressPackageStartupMessages(library(data.table))
source("66_noncg/shared_non_cg.R")
source("66_noncg/adult_cytosines.R")
setDTthreads(1L)
out <- "66_noncg/position"
dir.create(out,showWarnings = FALSE)
autosomes <- paste0("chr",1:19)
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste(autosomes,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(targets %in% autosomes))
lab <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c")
paths <- file.path(lab,c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed"))
mask <- rbindlist(lapply(paths,fread,header = FALSE,select = 1:3,col.names = c("chr","start","end")))
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
samples <- fread("01_measurements/tables/evoc_samples.tsv")
lags <- c(0L,1L,2L,3L,4L,5L,6L,8L,10L,12L,15L,20L,30L,40L,60L,100L,150L,200L)
cg_codes <- c("mCG","hCG","modCG")
contexts <- c("CAC","CAA","CAG","CAT","CTC","CC","otherCT",cg_codes)
cg_assays <- c("adult_gst","adult_ub","adult_ac","P12_gst","P13_gst")
np <- reticulate::import("numpy",convert = FALSE)

# 66j1.1  Compute the signal changes in each 50 bp bin before looking up sites
# The main adult GST pool excludes the 260404 pair. Use it separately.
# A within-genotype comparison is evaluated against adult GST alone.
signal_groups <- list()
for (name in c("adult_gst","adult_ub","adult_ac","adult_atac","P12_gst","P13_gst")) {
    group <- tracks[paste(stage,mark,sep = "_") == name]
    signal_groups[[name]] <- group[role == "primary"]
    if (name == "adult_gst") for (batch_id in sort(unique(group$batch))) {
        signal_groups[[paste(name,batch_id,sep = "_")]] <- group[batch == batch_id]
    }
}
print(rbindlist(signal_groups,idcol = "signal")[,.N,by = .(signal,condition)])
read_profiles <- function(ch) {
    mean_track <- function(rows) {
        stopifnot(nrow(rows) > 0)
        total <- read_track(ch, rows$track[1])
        for (id in rows$track[-1]) total <- total + read_track(ch,id)
        total / nrow(rows)
    }
    result <- list()
    for (name in names(signal_groups)) {
        table <- signal_groups[[name]]
        ctrl <- mean_track(table[condition == "ctrl"])
        mut <- mean_track(table[condition == "mut"])
        result[[name]] <- float32(log2((mut + .25) / (ctrl + .25)))
        if (name == "adult_gst") {
            result$adult_gst_raw <- float32(mut - ctrl)
            result$adult_gst_highpc <- float32(log2((mut + 1) / (ctrl + 1)))
        }
    }
    result
}

# 66j1.2  Exclude any center whose full profile reaches the chromosome
# edge or a masked bin. The terminal partial bin receives one extra step.
excluded_bins <- function(ch,n) {
    pad <- max(lags)
    blocked <- logical(n)
    blocked[seq_len(pad)] <- TRUE
    blocked[(n-pad):n] <- TRUE
    local_mask <- mask[chr == ch]
    for (i in seq_len(nrow(local_mask))) {
        first <- max(0L,local_mask$start[i] %/% 50L - pad)
        after <- min(n,(local_mask$end[i] + 49L) %/% 50L + pad)
        if (after > first) blocked[(first+1L):after] <- TRUE
    }
    blocked
}

# 66j1.3  Split by motif, the sign of the change and local CpG absence
# Weight each observation by its absolute change. A reference CpG whose
# two-base footprint touches [p-200,p+201) disqualifies a CH site from
# the no-CG subset, independently of the sequencing depth at that CpG.
site_profile <- function(ch,method,pair,p,code,delta,profiles,blocked,cpg) {
    changed <- which(!is.na(code) & abs(delta) > float32(1e-6))
    use <- changed[!blocked[p[changed] %/% 50L + 1L]]
    loc <- p[use]
    value <- delta[use]
    bin <- loc %/% 50L + 1L
    stopifnot(min(bin) > max(lags),max(bin) + max(lags) <= length(blocked))
    absent <- rep(FALSE,length(loc))
    if (method != "evoC") {
        absent <- findInterval(loc+201L,cpg,left.open = TRUE) == findInterval(loc-201L,cpg,left.open = TRUE)
    }
    cell <- (code[use]-1L)*4L + as.integer(absent)*2L + as.integer(value > 0)
    weight <- abs(value)
    count <- tabulate(cell + 1L,4L * length(contexts))
    valid <- which(count > 0L)
    base <- data.table(chr = ch,method,comparison = pair,context = contexts[(valid-1L) %/% 4L + 1L],
                       local = ifelse((valid-1L) %% 4L >= 2L,"noCG401","other"),
                       sign = ifelse((valid-1L) %% 2L == 1L,"positive","negative"),n = count[valid])
    # Reuse contiguous vectors between lag queries. bincount computes
    # a weighted sum in position order for each zero-based group index.
    group <- np$array(cell,dtype = "int32")
    mass <- np$array(weight,dtype = "float64")
    group_sum <- function(x) array_from_file(np$bincount(group,weights = x,minlength = length(count)))[valid]
    base[, mass := group_sum(mass)]
    stopifnot(sum(base$n) == length(loc),all(base$mass > 0))

    # 66j1.4  Pair equal distances to the left and right. At lag zero
    # the site gets the signal of its own 50 bp bin exactly once.
    index <- np$array(bin - 1L,dtype = "int32")
    sums <- list()
    checks <- list()
    for (label in names(profiles)) {
        y <- profiles[[label]]
        track <- np$array(y,dtype = "float64")
        result <- matrix(NA_real_,nrow = nrow(base),ncol = length(lags))
        for (j in seq_along(lags)) {
            lag <- lags[j]
            score <- if (lag == 0L) np$take(track,index) else
                np$multiply(.5,np$add(np$take(track,np$subtract(index,lag)),np$take(track,np$add(index,lag))))
            result[,j] <- group_sum(np$multiply(mass,score))
            # Check the two sides independently for the original probes.
            if (label == "adult_gst" && lag %in% c(0L,10L)) {
                direct <- rowsum(cbind(y[bin-lag]*weight,y[bin+lag]*weight),cell)
                stopifnot(all(as.integer(rownames(direct)) == valid-1L))
                error <- abs(rowMeans(direct) - result[,j])
                stopifnot(all(error <= 1e-5 + 1e-7 * abs(result[,j])))
                checks[[as.character(lag)]] <- cbind(base,data.table(distance = lag*50L,error))
            }
        }
        frame <- base[rep(seq_len(.N),times = length(lags))]
        frame[, `:=`(signal = label,distance = rep(lags*50L,each = nrow(base)),weighted_signal = as.vector(result))]
        sums[[label]] <- frame
    }
    cat(ch,method,pair,length(loc),"sites with nonzero contrasts in retained bins\n")
    list(sums = rbindlist(sums),checks = rbindlist(checks),
         support = data.table(chr = ch,method,comparison = pair,n_input = length(p),changed = length(changed),used = length(loc)))
}

# 66j1.5  Start with complete adult CpGs, then repeat at the positions
# actually measured in both members of each pair of pilot libraries.
for (ch in targets) {
    sig <- read_profiles(ch)
    blocked <- excluded_bins(ch,length(sig$adult_gst))
    sites <- adult_cpg(ch,samples)
    probes <- list()
    for (label in cg_codes) {
        z <- sites$complete
        code <- rep(match(label,contexts),nrow(z))
        probes[[label]] <- site_profile(ch,"evoC","all",z$pos,code,z[[label]],sig[cg_assays],blocked,sites$reference)
    }
    for (method in pilot_methods) {
        mice <- lapply(pilot_mice,function(id) {
            x <- read_pilot_sites(ch,paste(method,id,sep = "_"))
            x$c <- match(pair_contexts[pair_code[x$c+1L]],contexts)
            x
        })
        for (k in 1:6) {
            a <- mice[[comparison[k,1]]]
            b <- mice[[comparison[k,2]]]
            index <- common_positions(a$p,b$p)
            i <- index$i
            j <- index$j
            stopifnot(identical(a$c[i],b$c[j]))
            difference <- float32(b$v[j] - a$v[i])
            profile <- if (k %in% between_groups) sig else sig["adult_gst"]
            key <- paste(method,pair_names[k])
            probes[[key]] <- site_profile(ch,method,pair_names[k],a$p[i],a$c[i],difference,profile,blocked,sites$reference)
            rm(index,i,j,a,b,difference)
            invisible(gc(FALSE))
        }
        rm(mice)
        invisible(gc(FALSE))
    }
    records <- lapply(c("sums","checks","support"),function(name) rbindlist(lapply(probes,"[[",name)))
    names(records) <- c("sums","checks","support")
    records$masked <- which(blocked) - 1L
    saveRDS(records,file.path(out,paste0(ch,".rds")))
    cat("Saved",ch,nrow(records$sums),"signal totals in",out,"\n")
    rm(sig,sites,records,probes)
    invisible(gc(FALSE))
}
