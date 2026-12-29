# 53_sequence/section_53c_oxidation.R
# Are sequence preferences similar at the first and later oxidation steps?
# Unit: a six-base substrate in the rate experiment or a ten-base substrate in a titration.
# Inputs: 53a source catalog and two retained TET supplements.
# Outputs: 53_sequence/tables/{oxidation.rds,titration_profiles.tsv,substrate_rates.tsv}
# Working directory: research/R
# Rscript 53_sequence/section_53c_oxidation.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/sequence_preferences.R")
tables <- "53_sequence/tables"
rate_file <- supplement("public","PMC8786823","MOESM4")
archive <- supplement("public","PMC13659243","supplemental_files.zip")
workbook <- "TET_NAR_Supplementary_file_2.xlsx"
sheets <- c(B2=469L,B4=730L)

# 1. In the rate table, a 5mC substrate can require both oxidation
# steps before detection. Keep this distinct from the experiment starting
# with 5hmC. Normalize the four measured series separately to mean one.
rates <- readxl::read_excel(rate_file,sheet="Tabelle1",range="A5:E260",
                            col_names=c("context","TM1","TH1","TM2","TH2"))
rates$context <- clean_word(rates$context)
stopifnot(identical(rates$context,contexts(2)),min(as.matrix(rates[-1]))>0)
folds <- vapply(rates[-1],function(x) max(x)/min(x),0)
print(folds)
stopifnot(all(abs(folds/c(22,8.5,69,25)-1)<=.06))
relative <- rates %>% mutate(across(-context,~.x/mean(.x)),TM=(TM1+TM2)/2,TH=(TH1+TH2)/2)
write_precise(relative,file.path(tables,"substrate_rates.tsv"))

# 2. The second study measured two EC50s on longer sequences. Check
# the central CpG and the stated four-base context of each substrate
# before collapsing the other six bases. Lower EC50 implies a higher score.
path <- unzip(archive,files=workbook,exdir=tempdir())
experiments <- summaries <- list()
for (sheet in names(sheets)) {
  measurements <- readxl::read_excel(path,sheet=sheet)
  long <- measurements[["10-mer"]]
  short <- measurements[["4-mer"]]
  stopifnot(nrow(measurements)==sheets[sheet],all(substr(long,5,6)=="CG"),
            all(substr(long,4,7)==short),setequal(short,contexts(1)),
            min(measurements$EC50_1,measurements$EC50_2)>0)
  experiments[[sheet]] <- measurements
  summary <- measurements %>% group_by(context=.data[["4-mer"]]) %>%
     summarise(n=n(),rel_first=exp(-mean(log(EC50_1))),
               rel_further=exp(-mean(log(EC50_2))),.groups="drop") %>%
     mutate(sheet=sheet,rel_first=rel_first/mean(rel_first),rel_further=rel_further/mean(rel_further))
  summaries[[sheet]] <- summary
}
titration <- bind_rows(summaries) %>% select(sheet,context,n,rel_first,rel_further)
print(titration)
write_precise(titration,file.path(tables,"titration_profiles.tsv"))

# 3. Each titration carries half the final weight, independent of its
# number of substrates. Keep both normalized profiles for sensitivities.
first <- summaries$B2 %>% select(context,E1_1=rel_first,E2_1=rel_further)
second <- summaries$B4 %>% select(context,E1_2=rel_first,E2_2=rel_further)
ec50 <- inner_join(first,second,by="context",relationship="one-to-one") %>%
  mutate(E1=(E1_1+E1_2)/2,E2=(E2_1+E2_2)/2)
stopifnot(identical(ec50$context,contexts(1)))
print(filter(ec50,context=="ACGT"))
saveRDS(list(rates=rates,relative=relative,experiments=experiments,ec50=ec50),
        file.path(tables,"oxidation.rds"))
cat("Saved",sum(titration$n),"titration rows and",nrow(relative),"rate contexts in",tables,"\n")
