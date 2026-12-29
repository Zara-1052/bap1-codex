# 34_regional/section_34i_early_identity.R
# Do early H2A.Zac and H2A.Zub estimates depend on two uncertain library labels?
# Unit  one biological library on the unchanged 25 kb compartment masks
# Inputs  34d measurements, 34e site assignments and the 02 identity manifests
# Outputs  34_regional/identity/{models.tsv,libraries.tsv.gz,ranks.rds,
#          correlations.tsv,contrasts.tsv,changed_bins.tsv}
# Working directory  research/R. Rscript 34_regional/section_34i_early_identity.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("shared/identity_effects.R")
source("34_regional/regional_assays.R")
setDTthreads(1L)
folder <- "34_regional/tables"
out <- "34_regional/identity"
dir.create(out,showWarnings = FALSE)
files <- c(recorded = "02_chromatin_signals/tables/chromatin_tracks.tsv",
          exchange = "02_chromatin_signals/identity/exchange.tsv",
          exclude = "02_chromatin_signals/identity/exclude.tsv")
profiles <- readRDS(file.path(folder,"multi25.rds"))[clean == TRUE]
groups <- readRDS(file.path(folder,"multi25_membership.rds"))
metadata <- fread(file.path(folder,"multi25_metadata.tsv"),colClasses = c(batch = "character"))
marks <- c("zac","zub")
ambiguous <- c("early_zac_mut_all_3","early_zub_mut_all_2")
for (key in c("chrom","start","end")) stopifnot(identical(groups$coordinates[[key]],profiles[[key]]))

# 34i.1  Keep the same measurements and replace only the two labels
# One scenario exchanges mark names. The other removes both records,
# retaining four early controls and three early mutants per mark.
assignments <- lapply(files,function(path) {
    catalog <- fread(path)[role == "primary"]
    use <- metadata[track %in% catalog$track | mark %in% dna_marks]
    m <- match(use$track,catalog$track)
    use[!is.na(m),mark := catalog$mark[m[!is.na(m)]]]
    stopifnot(all(use$mark[!use$track %in% ambiguous] == metadata$mark[match(use$track[!use$track %in% ambiguous],metadata$track)]))
    use
})
print(rbindlist(assignments,idcol = "version")[stage == "early" & mark %in% marks,
             .N,by = .(version,mark,condition)])

# 34i.2  Refit every member of the multiple-testing family
# Keep 34e's fitted library-level model as the basis for the two BH
# adjustments. For the affected early marks separately retain Welch
# intervals and all label allocations preserving the observed group sizes.
fits <- libraries <- list()
for (version in names(assignments)) {
    assays <- split(assignments[[version]],by = c("stage","mark"),sorted = TRUE)
    for (boundary in c("historical","exact")) {
        selection <- groups[[boundary]]
        all_subsets <- list()
        for (name in names(selection)) {
            high <- selection[[name]] == 1L
            low <- selection[[name]] == -1L
            results <- lapply(assays,function(a) {
                z <- regional_test(profiles,a,high,low,name)
                if (a$stage[1] == "early" && a$mark[1] %in% marks) {
                    sensitivity <- identity_contrast(z$libraries$difference,a$condition == "mut",a$batch)
                    stopifnot(abs(sensitivity$delta - z$summary$contrast) < 1e-12)
                    z$summary[, `:=`(welch_low = sensitivity$lo,welch_high = sensitivity$hi,
                           welch_p = sensitivity$p,n_perm = sensitivity$n_perm,p_perm = sensitivity$p_perm)]
                }
                z
            })
            tests <- rbindlist(lapply(results,"[[","summary"),fill = TRUE)
            tests[,q_within_comparison := p.adjust(p,"BH")]
            all_subsets[[name]] <- tests
            values <- rbindlist(lapply(results,"[[","libraries"))
            tag <- paste(version,boundary,name)
            libraries[[tag]] <- cbind(data.table(version,boundary),values)
        }
        panel <- rbindlist(all_subsets)
        panel[,q_across_all := p.adjust(p,"BH")]
        fits[[paste(version,boundary)]] <- cbind(data.table(version,boundary),panel)
    }
}
models <- rbindlist(fits)
write_precise(models,file.path(out,"models.tsv"))
write_precise(rbindlist(libraries),file.path(out,"libraries.tsv.gz"))
reference <- models[version == "recorded",.(boundary,stage,mark,subset,earlier = contrast,
                 recorded_p = p,recorded_q = q_across_all,recorded_local_q = q_within_comparison)]
impact <- reference[models[version != "recorded"],on = c("boundary","stage","mark","subset")]
impact[, `:=`(sign_change = sign(earlier) != sign(contrast),p_change = (recorded_p < .05) != (p < .05),
        q_change = (recorded_q < .05) != (q_across_all < .05),
        local_q_change = (recorded_local_q < .05) != (q_within_comparison < .05))]
write_precise(impact,file.path(out,"contrasts.tsv"))
print(impact[stage == "early" & mark %in% marks & boundary == "historical",
        .(subset,mark,version,earlier,contrast,lo,hi,n_perm,p_perm,q_change)])

# 34i.3  Keep the library ranks fixed, then re-average by mark
# Downstream adult axes use adult effects. Among early endpoints, only
# these two columns vary. The normal PC1 decisions and DNA are unchanged.
original <- assignments$recorded[stage == "early" & mark %in% marks]
scores <- column_ranks(as.matrix(profiles[,original$track,with = FALSE]))
selected <- profiles$both & profiles$flip
correlations <- list()
bin <- copy(groups$coordinates)
for (version in names(assignments)) for (label in marks) {
    set <- assignments[[version]][stage == "early" & mark == label]
    ctrl <- replicate_means(scores[,set[condition == "ctrl",track],drop = FALSE])
    mut <- replicate_means(scores[,set[condition == "mut",track],drop = FALSE])
    y <- mut - ctrl
    name <- paste(version,label,sep = "_")
    bin[, (name) := y]
    correlations[[name]] <- rbindlist(lapply(c("P13_change","adult_change","did"),function(field)
         data.table(version,measurement = paste0("early_",label,"_response"),score = field,n = sum(selected),
             rho = cor(y[selected],profiles[[field]][selected],method = "spearman"))))
}
changes <- list()
for (label in marks) for (version in c("exchange","exclude")) {
    a <- bin[[paste0("recorded_",label)]]
    b <- bin[[paste(version,label,sep = "_")]]
    changes[[paste(label,version)]] <- data.table(mark = label,version,n = length(a),
             changed = sum(a != b),sign_changes = sum(sign(a) != sign(b)),
             marked_shift_sign_changes = sum(sign(a[selected]) != sign(b[selected])),max_abs = max(abs(b-a)))
}
print(rbindlist(changes))
write_precise(rbindlist(changes),file.path(out,"changed_bins.tsv"))
saveRDS(bin,file.path(out,"ranks.rds"))
write_precise(rbindlist(correlations),file.path(out,"correlations.tsv"))
cat("Saved original, exchanged and exclusion estimates under",out,"\n")
