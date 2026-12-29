source("verification/contacts/partner_results.R")
x <- fread(file.path(out,"pif_margin.tsv"))
reserved <- fread(file.path(archive,"pif_pairs_holdout.tsv.gz"))
z <- reserved[method=="ice" & readout=="oe" & score %in% c("me3_d","me3_a_d","me3_b_d"),
              .(panel,score,n,adult_effect,adult_low,adult_high,jack_adult_low,jack_adult_high)]
z[,library_inside:=pmax(abs(adult_low),abs(adult_high))<=.05]
z[,chromosome_inside:=pmax(abs(jack_adult_low),abs(jack_adult_high))<=.05]
z[,both_inside:=library_inside & chromosome_inside]
summary <- fread(file.path(out,"pif_contact_summary.tsv"))
source <- rbindlist(setNames(lapply(scopes,function(s) outcome_files(paste0("direct_",s))$b[
             score=="ac_d" & readout=="oe" & subset %in% c("all","ac")]),scopes),idcol="scope")
write_comparisons(list(check_columns(x,z,"margin membership",tolerance=2e-9,exact="n"),
    check_columns(summary,source,"direct summary",fields=names(summary),exact=c("n","same_choice"),
                  tolerance=2e-9)),"29p16.tsv")
