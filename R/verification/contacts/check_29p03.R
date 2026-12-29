# Compare the exact summit and restriction-fragment assignments at each
# handoff. The biological reference inputs stay out of the R calculations.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "29_contacts/tables"
source_files <- "../investigations/polycomb/results"
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/riegman")
checks <- list()
for (name in c("riegman_sources.tsv","riegman_boundaries.tsv","zic_region_genes.tsv",
               "zic_riegman.tsv","events_pif_links.tsv.gz","events_all_annotations.tsv.gz")) {
  a <- fread(file.path(out,name),na.strings=c("NA",""))
  b <- fread(file.path(source_files,name),na.strings=c("NA",""))
  stopifnot(identical(names(a),names(b)))
  checks[[name]] <- check_columns(a,b,name)
}
p7 <- readRDS(file.path(out,"p7_contacts.rds"))
ref <- as.data.table(read_parquet(file.path(work,"contacts.parquet")))
print(str(ref,nchar.max=40))
stopifnot(identical(names(p7),names(ref)))
checks$interactions <- check_columns(p7,ref,"full P7 capture matrix")
# Reproduce the failed all-column matching operation before the IDs
# replaced the unreliable bait names. The original stopped at the
# assertion on the number of marked interactions.
matched <- fread(file.path(out,"marked_p7_ids.tsv.gz"))
headers <- c("bait_name","bait_position","PIF_position","interaction_ID","interaction_type")
old <- merge(p7,matched[,..headers],by=headers,all.x=FALSE,all.y=FALSE)
stopifnot(nrow(old)==0,!any(matched$all_fields_match),sum(p7$active)==nrow(matched))
ids <- fread(file.path(out,"riegman_identifiers.tsv"))
stopifnot(!ids[1,biorxiv],ids[1,reviewed],ids[2,biorxiv])
# The first pif_support checked any gene at a central base against
# a coding gene anywhere in the peak. List every discordant site.
sites <- readRDS("29_joint/tables/matched_relative.rds")
events <- fread(file.path(out,"events_all_annotations.tsv.gz"),na.strings=c("NA",""))
stopifnot(identical(sites$landmark,events$landmark))
audit <- events[,.(landmark,chrom,center,relative_new,all_name,all_gene_type,coding_body_names,
                   whole_peak_coding=sites$any_body,summit_any=!is.na(all_name),
                   summit_coding=coding,summit_noncoding_only=noncoding_only)]
failed <- audit[whole_peak_coding!=summit_any]
print(failed[,.N,by=.(relative_new,whole_peak_coding,summit_noncoding_only)])
stopifnot(nrow(failed)>0)
fwrite(failed,"verification/contacts/29p03_previous_assertion.tsv",sep="\t",na="NA")
initial <- fread("verification/contacts/29p03_quoted_missing.tsv.gz",na.strings=c("NA",""))
print(data.table(field=names(events),initial_missing=colSums(is.na(initial)),
                 final_missing=colSums(is.na(events)))[initial_missing!=final_missing])
write_comparisons(checks,"29p03.tsv")
