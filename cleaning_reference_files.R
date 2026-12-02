
# cleaning_reference_files.R - clean the bespoke GO annotation file
library(tidyverse)
dir.create("data/clean", showWarnings = FALSE)

# Profile the raw GO file (how the problems were found)
table(count.fields("data/bespokeTask_GO.txt", sep = "\t", quote = ""))  # columns per line
tail(readLines("data/bespokeTask_GO.txt"), 1)          # look at the last line

# GO annotations (bespoke task) 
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
