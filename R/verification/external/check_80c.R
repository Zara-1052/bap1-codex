# Rscript verification/external/check_80c.R
source("verification/core/compare.R")
a <- read_tsv("80_discordance/tables/marks.tsv")
b <- read_tsv("../investigations/discordance/results/marks.tsv")
b$expected[b$expected==""] <- NA_character_
# The old HDF5 directory was retired. Check both locations explicitly,
# preserving the original filename before comparing the shared identity.
i <- b$kind=="track"
stopifnot(identical(a$name,b$name),identical(a$kind,b$kind),
    all(dirname(b$file[i])=="/data2/codex/work/retained/signal"),
    all(dirname(a$file[i])=="02_chromatin_signals/bins"),
    all(basename(a$file[i])==basename(b$file[i])))
data.table::fwrite(data.frame(name=a$name[i],earlier=b$file[i],current=a$file[i]),
    "verification/external/80c_grid_paths.tsv",sep="\t")
a$file[i] <- basename(a$file[i])
b$file[i] <- basename(b$file[i])
test <- compare_tables(a,b,"assay metadata")
save_comparison(test,"verification/external/80c.tsv")
