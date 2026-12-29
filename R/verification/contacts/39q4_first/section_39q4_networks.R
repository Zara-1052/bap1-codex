# 39_trans/section_39q4_networks.R
# Which pairs enter the union, and which genotype selected them?
# Unit  one chromosome pair and its two native 100 kb midpoints
# Inputs  39q1 original, 39q2 normalized and 39q3 depth-matched tests
# Outputs  39_trans/tables/{network_calls.tsv.gz,unions.tsv.gz,network_counts.tsv,
#          genome_attribution.tsv,old_significance.tsv,call_changes.tsv.gz}
# Working directory  research/R. Rscript 39_trans/section_39q4_networks.R

source("39_trans/maps.R")
source("39_trans/significance.R")
np <- reticulate::import("numpy",convert = FALSE)
policies <- c("installed","single","unordered","actual_grid","trans_only")
coordinate <- c("chr1","mid1","chr2","mid2")
calls <- diagnostics <- genome <- list()

# 39q4.1  Restore unmasked calls and the historical denominator distinction
# The earlier review counted every entry in its sorted array, including
# the few valid cis tests. Separate those tests from missing-weight
# trans pixels when attributing the excess over finite-weight calls.
read_test <- function(section,id,kind) {
    fread(file.path(out,section,paste0(id,"_",kind,".tsv.gz")))
}
for (name in samples$id) {
    earlier <- read_test("raw_fit",name,"tests")
    pixels <- read_test("normalized",name,"candidates")
    ranked <- read_test("normalized",name,"curves")
    stopifnot(identical(pixels$bin1,ranked$bin1),identical(pixels$bin2,ranked$bin2))
    observed <- read_test("raw_fit",name,"counts")
    extra <- observed[which(missing==2L & q_file<.001),sum(multiplicity)]
    counts <- earlier[, .(id, all_calls = audit_001, finite_trans = finite_only, original_trans = original,
               previous_excess = audit_001 - finite_only, missing_trans = extra,
               cis = audit_001-original, original_anchors = revised, once_anchors = revised_once)]
    stopifnot(counts$previous_excess == counts$missing_trans+counts$cis)
    genome[[name]] <- counts
    diagnostics[[name]] <- pixels[, .(id=name, raw = sum(anchor_call),
                      normalized = sum(q_corr_all<.001), only_trans = sum(q_corr_inter<.001),
                      plus_spline = sum(ranked$plus_cis), median_product = median(bnorm1*bnorm2,na.rm = TRUE),
                      median_lost = median((bnorm1*bnorm2)[anchor_call & q_corr_all>=.001],na.rm = TRUE),
                      median_retained = median((bnorm1*bnorm2)[anchor_call & q_corr_all<.001],na.rm = TRUE))]
    rules <- list(q_file = pixels$q_file, q_corr_all = pixels$q_corr_all,
              q_corr_inter = pixels$q_corr_inter,q_corr_once = pixels$q_corr_once)
    for (policy in names(rules)) {
        selected <- which(rules[[policy]]<.001)
        calls[[paste(name,policy)]] <- cbind(pixels[selected,.(chr1,mid1,chr2,mid2,bin1,bin2,
                    contactCount=count,p=if (policy=="q_file") p_file else p_corr)],
                    policy=policy,id=name,q=rules[[policy]][selected])
    }
    # Only the selected set is used for the approximate spline contrast.
    # There is no common q for mixed genotype selections in that test.
    selected <- which(ranked$plus_cis)
    calls[[paste(name,"plus_spline")]] <- cbind(pixels[selected,.(chr1,mid1,chr2,mid2,bin1,bin2,contactCount=count)],
                    policy="plus_spline",id=name,p=NA_real_,q=NA_real_)

    # 39q4.2  Match the revised laboratory screening on printed q ---------
    matched <- read_test("matched",name,"candidates")
    for (policy in policies) {
        selected <- which(matched[[paste0("called_",policy)]])
        labels <- printed_tail(matched[[paste0("q_",policy)]][selected])
        calls[[paste(name,policy)]] <- cbind(matched[selected,.(chr1,mid1,chr2,mid2,bin1,bin2,
                  contactCount=thinned,p=printed_tail(p),bias1,bias2,ExpCC=printed_expected(expected))],
                  policy=policy,id=name,q=labels)
    }
}
counts <- rbindlist(genome)
print(counts)
write_precise(counts,file.path(out,"genome_attribution.tsv"))
write_precise(rbindlist(diagnostics),file.path(out,"old_significance.tsv"))
calls <- rbindlist(calls,fill=TRUE)
calls <- merge(calls,samples[,.(id,age,group)],by="id",sort=FALSE)
stopifnot(!anyDuplicated(calls,by = c("policy","id",coordinate)))

# 39q4.3  Keep the lower q at a duplicated position, retaining both flags -
# The published union sorts the concatenated control and mutant rows by
# increasing q. Explicitly reuse its numerical tie order for the two
# zero p-values at P13. The contact measurement itself is at full depth.
choose_union <- function(x) {
    x <- x[order(group)]
    order_index <- if (all(is.na(x$q))) seq_len(nrow(x)) else
        as.integer(array_from_file(np$argsort(np$array(x$q),kind = "quicksort")))+1L
    ordered <- x[order_index]
    first <- ordered[!duplicated(ordered,by=coordinate)]
    first[, in_ctrl := !is.na(x[group=="ctrl"][first,on=coordinate,which=TRUE])]
    first[, in_mut := !is.na(x[group=="mut"][first,on=coordinate,which=TRUE])]
    first[, origin := fifelse(in_ctrl & in_mut,"both",fifelse(in_ctrl,"control_only","mutant_only"))]
    first[, position := seq_len(.N)]
    first
}
union <- calls[,choose_union(.SD),by=.(policy,age)]
summary <- union[,.(ctrl=sum(in_ctrl),mut=sum(in_mut),union=.N,both=sum(in_ctrl & in_mut)),by=.(age,policy)]
print(summary)
write_precise(calls,file.path(out,"network_calls.tsv.gz"))
write_precise(union,file.path(out,"unions.tsv.gz"))
write_precise(summary,file.path(out,"network_counts.tsv"))

# 39q4.4  Expose every membership change after matching -------------------
# Missing columns in the wide table represent absence from a version,
# not a measured contact frequency of zero.
selections <- dcast(union,age + chr1 + mid1 + chr2 + mid2 ~ policy,value.var="origin")
selections[, `:=`(lost_from_original = !is.na(q_file) & is.na(installed),
              added_to_original = is.na(q_file) & !is.na(installed),
              added_by_single_count = is.na(installed) & !is.na(single),
              added_by_direct_count = is.na(installed) & !is.na(actual_grid))]
print(selections[, .(lost = sum(lost_from_original),added = sum(added_to_original),
               single = sum(added_by_single_count),direct = sum(added_by_direct_count)), by=age])
write_precise(selections,file.path(out,"call_changes.tsv.gz"))
cat("Saved all genotype-specific calls, flags and unions in",out,"\n")
