# 39_contact_reviews/section_39l1_direct_contacts.R
# Do explicit pixels recover the compressed panel and margin calculations?
# Unit  an unordered eligible pair, then its panel-specific total
# Inputs  32b short 5 kb diagonals, 37c raw 25 kb Coolers, 39g2 grid, 39h2 estimates
# Outputs  39_contact_reviews/tables/{recount.tsv.gz,dual_solver.tsv,dual_coefficients.rds}
# Working directory  research/R. Rscript 39_contact_reviews/section_39l1_direct_contacts.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/library_preferences.R")
source("39_contact_reviews/measure_direct.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
grid <- readRDS(file.path(out, "grid.rds"))
samples <- fread("37_nuclear/tables/lab25_sources.tsv")
short_panels <- c("hub","hub_joint","ordinary")
panels <- c(short_panels,"ac_top","early_hub")
trans_pairs <- list(c("chr11","chr15"),c("chr18","chr19"))
dual_samples <- c("adult_ctrl_M1","P13_mut_M3")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39l1.1  Recount individual short pairs from the 5 kb source diagonals ---
# Enumerate positions with a partner in the chosen panel, then sum the
# 25 child-bin pixels. Compare both raw and ICE-weighted observations.
direct_library <- function(index) {
    record <- samples[index]
    id <- record$sample
    file <- open_cooler(record$file)
    on.exit(file$close())
    meta <- cooler_index(file,25000L)
    chr <- meta$chromosomes[cooler_values(file[["bins/chrom"]]) + 1L]
    stopifnot(identical(chr,grid$chrom),all(grid$start == cooler_values(file[["bins/start"]])))
    weight <- cooler_values(file[["bins/GW_ICE"]])
    median_ice <- median(weight[grid$chrom %in% autosomes & is.finite(weight) & weight > 0])
    scale <- weight / median_ice
    source <- fread(file.path(out,"panel_blocks",paste0(id,"_blocks.tsv.gz")))
    estimates <- list()
    direct <- function(label, a, b, scheme_name, feature, field, value, tolerance = 1e-8) {
        row <- source[band == label & chr_a == a & chr_b == b & scheme == scheme_name & panel == feature]
        stopifnot(nrow(row) == 1L)
        prior <- row[[field]]
        discrepancy <- abs(value - prior) / max(1,abs(prior))
        if (!is.finite(discrepancy) || discrepancy > tolerance) {
            print(row)
            stop("Mismatch in ", field, " actual ", value, ", discrepancy ", discrepancy)
        }
        data.table(sample = id, band = label, chr_a = a, chr_b = b, scheme = scheme_name,
                   panel = feature, which = field, original = prior, check = value, error = discrepancy)
    }
    for (ch in autosomes) {
        rows <- which(grid$chrom == ch)
        bins <- grid[rows]
        band5 <- readRDS(file.path("32_promoters/tables/maps",paste0(id,"_",ch,".rds")))
        for (panel in short_panels) {
            member <- which(bins[[panel]])
            x <- rep(member,each = 36L)
            y <- x + rep(4:39,length(member))
            selected <- which(y %in% member)
            x <- x[selected]
            y <- y[selected]
            raw <- numeric(length(x))
            if (length(x)) for (left in 0:4) for (right in 0:4) {
                i <- 5L * (x - 1L) + left
                j <- 5L * (y - 1L) + right
                raw <- raw + band5[cbind(i+1L,j-i+1L)]
            }
            for (scheme in c("raw","balanced")) {
                count <- if (scheme == "raw") sum(raw) else sum(raw * scale[rows[x]] * scale[rows[y]])
                estimates[[length(estimates)+1L]] <- direct("short",ch,ch,scheme,panel,"observed",count)
                estimates[[length(estimates)+1L]] <- direct("short",ch,ch,scheme,panel,"n_pairs",length(x),0)
            }
        }
    }

    # 39l1.2  For trans contacts, sum entire rectangular submatrices ------
    # No category collapse enters this check. Each endpoint total is
    # specific to a single other chromosome.
    for (pair in trans_pairs) {
        a <- pair[1L]
        b <- pair[2L]
        i <- which(grid$chrom == a)
        j <- which(grid$chrom == b)
        left <- i[grid$valid[i]]
        right <- j[grid$valid[j]]
        tile <- dense_tile(file,meta,a,b)[grid$valid[i],grid$valid[j]]
        for (scheme in c("raw","balanced")) {
            v <- if (scheme == "raw") tile else tile * outer(weight[left],weight[right]) / median_ice^2
            stopifnot(all(is.finite(v)))
            for (panel in panels) {
                p <- grid[[panel]][left]
                q <- grid[[panel]][right]
                selected <- v[p,q,drop = FALSE]
                counts <- c(n_pairs = length(selected), observed = sum(selected), uniform = length(selected) * mean(v),
                      conditional = sum(v[p, ,drop = FALSE]) * sum(v[, q, drop = FALSE]) / sum(v))
                for (field in names(counts)) {
                    estimates[[length(estimates)+1L]] <- direct("trans",a,b,scheme,panel,field,counts[[field]])
                }
            }
        }
    }

    # 39l1.3  Fit every eligible chr19 pixel in two independent samples ----
    # This direct log-linear optimization does not employ FFT updates.
    # Compare all three bands and all five fixed panels to the original
    # per-chromosome estimates, including zero-count pixels.
    diagnostics <- coefficients <- list()
    if (id %in% dual_samples) {
        ch <- "chr19"
        rows <- which(grid$chrom == ch)
        good <- grid$valid[rows]
        matrix <- dense_tile(file,meta,ch,ch)
        weighted <- matrix * outer(weight[rows],weight[rows]) / median_ice^2
        eligible <- outer(good,good,"&") & col(matrix) - row(matrix) >= 4L
        addresses <- which(t(eligible),arr.ind = TRUE)
        delta <- addresses[, 1L] - addresses[, 2L]
        for (label in names(cis_limits)) {
            limits <- cis_limits[[label]]
            selected <- which(delta >= limits[1L] & delta < limits[2L])
            i <- addresses[selected,2L]
            j <- addresses[selected,1L]
            y <- weighted[cbind(i,j)]
            fit <- fit_dual(i,j,y,length(rows))
            diagnostics[[label]] <- data.table(sample = id, band = label, pairs = length(y),
                          evaluations = fit$evaluations, relative_gradient = fit$gradient)
            coefficients[[label]] <- fit$coefficient
            gap <- j - i
            rates <- rowsum(y,gap)
            totals <- tabulate(gap, length(rows))
            baseline <- numeric(length(rows))
            at <- as.integer(rownames(rates))
            baseline[at] <- rates[,1L] / totals[at]
            for (panel in panels) {
                use <- grid[[panel]][rows[i]] & grid[[panel]][rows[j]]
                estimates[[length(estimates)+1L]] <- direct(label,ch,ch,"balanced",panel,"observed",sum(y[use]))
                estimates[[length(estimates)+1L]] <- direct(label,ch,ch,"balanced",panel,"uniform",sum(baseline[gap[use]]))
                estimates[[length(estimates)+1L]] <- direct(label,ch,ch,"balanced",panel,"conditional",
                                                            sum(fit$counts[use]),2e-5)
            }
        }
    }
    cat("Checked",id,"in direct maps\n")
    list(checks = rbindlist(estimates), diagnostics = rbindlist(diagnostics), coefficients = coefficients)
}
checked <- parallel::mclapply(seq_len(nrow(samples)), direct_library, mc.cores = workers, mc.preschedule = FALSE)
bad <- which(!vapply(checked,is.list,TRUE))
if (length(bad)) stop(samples$sample[bad[1L]]," ",checked[[bad[1L]]])
recount <- rbindlist(lapply(checked,"[[","checks"))
diagnostics <- rbindlist(lapply(checked,"[[","diagnostics"),fill = TRUE)
print(recount[, .(tests = .N,worst = max(error)),by = .(band,which)])
print(diagnostics)
saveRDS(setNames(lapply(checked,"[[","coefficients"),samples$sample),file.path(out,"dual_coefficients.rds"))
write_precise(recount,file.path(out,"recount.tsv.gz"))
write_precise(diagnostics,file.path(out,"dual_solver.tsv"))
cat("Saved direct contact and solver checks in",out,"\n")
