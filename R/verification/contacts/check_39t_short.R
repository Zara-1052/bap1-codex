# The 10% short-cis table has no launch log. Preserve the sequence at
# the documented seed. Test conventional batch sizes and orderings and
# require all three printed statistics to match on independent marks.
source("39_trans/saddle_inputs.R")
source("39_trans/saddle_scores.R")
stage <- "adult"
probes <- c(100L,200L,250L,500L,1000L,2000L,5000L,10000L)
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(12345L)
n <- 135L
positions <- array_from_file(rng$integers(0L,n,size=reticulate::tuple(20000L,n)))
weights <- t(apply(positions+1L,1L,tabulate,nbins=n))
ref <- fread(file.path(root,"blacklist_masked",stage,"self_association_scores_25kb_shortcis.csv"))
ctrl <- readRDS(file.path(folder,paste0(stage,"_ctrl_blocks.rds")))
mut <- readRDS(file.path(folder,paste0(stage,"_mut_blocks.rds")))
key <- "K119ub_shortcis_fixedctrl_4"
effects <- log2(weight_scores(mut[[key]],weights)/weight_scores(ctrl[[key]],weights))
checks <- list()
for (n_boot in probes) {
    for (start in intersect(seq.int(0L,20000L-n_boot,by=n_boot),0:10000)) {
        x <- effects[start+seq_len(n_boot)]
        actual <- quantile(x,c(.025,.5,.975),names=FALSE)
        y <- ref[mark=="K119ub" & partition=="fixedctrl"]
        original <- c(y$boot_lo,y$boot_med,y$boot_hi)
        checks[[length(checks)+1L]] <- data.table(draws=n_boot,start,max_error=max(abs(actual-original)))
    }
}
d <- rbindlist(checks)
print(d[order(max_error)][1:8])
write_precise(d,"verification/contacts/39t_short_draws.tsv")
# If the original job used a shorter prefix, its median must equal
# either the central order statistic or the average of the two central
# statistics. Check this necessity at every available prefix, retaining
# the fixed recorded seed and full spatial unit.
m <- original[2L]
part <- cumsum(effects<m)
index <- seq_along(effects)
left <- cummax(ifelse(effects<m,effects,-Inf))
right <- cummin(ifelse(effects>=m,effects,Inf))
near <- which(abs(effects-m)<1e-10)
even <- which(index%%2==0 & part==index/2 & abs((left+right)/2-m)<1e-10)
odd <- if (length(near)) which(index%%2==1 & index>=min(near) & part==(index-1L)/2) else integer()
suitable <- sort(c(even,odd))
possible <- data.table(n=suitable,largest_error=vapply(suitable,function(k) {
    max(abs(quantile(effects[seq_len(k)],c(.025,.5,.975),names=FALSE)-original))
},0))
print(possible)
write_precise(possible,"verification/contacts/39t_short_prefix.tsv")
