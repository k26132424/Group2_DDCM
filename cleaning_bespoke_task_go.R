library(tidyverse)
dir.create("data/clean", showWarnings = FALSE)

# inspect raw GO file
table(count.fields("data/bespokeTask_GO.txt", sep = "\t", quote = "")) 
tail(readLines("data/bespokeTask_GO.txt"), 1) 

# add headers 
go_cols <- c("db", "db_object_id", "symbol", "qualifier", "go_id", "reference", "evidence_code",
             "with_from", "aspect", "object_name", "synonym", "object_type", "taxon", "date",
             "assigned_by", "annotation_extension", "gene_product_form_id")
go <- read.delim("data/bespokeTask_GO.txt", header = FALSE, col.names = go_cols,
                 colClasses = "character", quote = "", na.strings = "", fill = TRUE,
                 strip.white = TRUE) |>
  group_by(db_object_id) |>
  mutate(object_name = object_name[which.max(nchar(object_name))]) |>    # repair cut-off name
  fill(synonym, object_type, taxon, date, assigned_by, .direction = "downup") |>  # fill the cut-off row
  ungroup()

# checks
nrow(go)                          # expect 72408
colSums(is.na(go))                # only the last 2 columns should be NA

# Save 
write.csv(go, "data/clean/go_clean.csv", row.names = FALSE, fileEncoding = "UTF-8")
