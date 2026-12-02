library("tidyverse")

# 1. Combine the 28k analysis files into one table ----
files <- list.files("data/group2_data/", pattern = "\\.csv$", full.names = TRUE)

# read every file as two text columns (field, value), tagged with its file name
long <- files |> 
  set_names() |>
  map_dfr(read.csv, header = FALSE, col.names = c("field", "value"), colClasses = "character", .id = "file")

# fix inconsistent field names found in files
long <- long|>
  mutate(field = tolower(field),
         field= case_when(field == "pvalue" ~ "p_value",
                          field == "lacz_" ~ "lacz_eye",
                          field %in% c("blood", "brain", "colon") ~ paste0("lacz_", field),
                          TRUE ~ field))

# check
count(long, field)

# turn sideways -> one row per analysis
analysis <- pivot_wider(long, names_from = field, values_from = value)
dim(analysis)
# which analysis is missing its life stage
analysis |> filter(is.na(mouse_life_stage)) |> select(file, analysis_id, gene_symbol, parameter_stable_id)

# how many missing values in each column
colSums(is.na(analysis)) 



#  Profile every column against the SOP
#  Text length of every column , to compare with SOP minValue/maxValue
analysis |>
  summarise(across(-file, ~ paste(range(nchar(.x), na.rm = TRUE), collapse = "-"))) |>
  pivot_longer(everything(), names_to = "field", values_to = "length_range") |>
  print(n = 30)
# Columns that may only contain a fixed list of values (SOP lists them)
count(analysis, strain_name)
count(analysis, mouse_life_stage)
analysis |> select(starts_with("lacz_")) |> pivot_longer(everything()) |> count(value)
#  p-values: must be between 0 and 1
p <- as.numeric(analysis$p_value)
summary(p)
sum(p < 0 | p > 1, na.rm = TRUE)     # how many are outside 0-1
analysis$p_value[is.na(p) & !is.na(analysis$p_value)]  

# Duplicates
sum(duplicated(analysis$analysis_id))                  # same ID twice
sum(duplicated(select(analysis, -file, -analysis_id))) # same content under a different ID

# IDs and symbols
analysis |> filter(!grepl("^MGI:[0-9]+$", gene_accession_id)) |> count(gene_accession_id)
analysis |> filter(!grepl("^[A-Za-z0-9.-]+$", gene_symbol)) |> count(gene_symbol)
analysis |> distinct(gene_accession_id, gene_symbol) |> count(gene_accession_id) |> filter(n > 1)

# Clean values 

# helper: match messy text to an allowed list by comparing letters/numbers only
match_allowed <- function(x, allowed) {
  key <- function(v) tolower(gsub("[^A-Za-z0-9]", "", v))
  allowed[match(key(x), key(allowed))]
}
# allowed values, copied from the SOP
stages <- c("E9.5", "E12.5", "E15.5", "E18.5", "Early adult", "Late adult", "Middle aged adult")
lacz   <- c("No data", "ambiguous", "expression", "imageOnly", "no expression", "tissue not available")

# fixed-list columns, gene ID prefix, p-values
clean <- analysis |>
  mutate(gene_accession_id = if_else(grepl("^[0-9]+$", gene_accession_id),
                                     paste0("MGI:", gene_accession_id), gene_accession_id),
         mouse_life_stage = match_allowed(mouse_life_stage, stages),
         across(starts_with("lacz_"), ~ match_allowed(.x, lacz)),
         p_value = suppressWarnings(as.numeric(trimws(p_value))),
         p_value = if_else(p_value >= 0 & p_value <= 1, p_value, NA))

write.csv(analysis, "data/analysis_combined_raw.csv", row.names = FALSE)

# check: these should now only show allowed values (+ NA)
count(clean, mouse_life_stage)
clean |> select(starts_with("lacz_")) |> pivot_longer(everything()) |> count(value)
summary(clean$p_value)
colSums(is.na(clean))

# helper: letters/numbers only, upper case - groups different spellings of the same value
key <- function(v) toupper(gsub("[^A-Za-z0-9]", "", v))

# helper: replace each value by the most common spelling that has the same key
most_common <- function(x) {
  top <- tibble(x, k = key(x)) |> filter(!is.na(x)) |> count(k, x) |>
    slice_max(n, by = k, with_ties = FALSE)
  top$x[match(key(x), top$k)]
}

#  parameter IDs (format PREFIX_PROC_000_000, or M-G-P_000_000_000)
ok_id <- "^(M-G-P|[A-Z]+)_[A-Z0-9]+_[0-9]{3}_[0-9]{3}$"
strip_id <- function(x) gsub("^_|_$", "", gsub("_+", "_", toupper(gsub("[^A-Za-z0-9_]", "", x))))
clean <- clean |>
  mutate(parameter_stable_id = most_common(parameter_stable_id),
         parameter_stable_id = if_else(grepl(ok_id, parameter_stable_id), parameter_stable_id, strip_id(parameter_stable_id)),
         parameter_stable_id = if_else(grepl(ok_id, parameter_stable_id), parameter_stable_id, NA))

# gene symbols: majority vote per gene ID, using gene_symbol AND the start of allele_symbol
votes <- bind_rows(transmute(clean, gene_accession_id, s = gene_symbol),
                   transmute(clean, gene_accession_id, s = sub("<.*", "", allele_symbol))) |>
  mutate(s = gsub("[^A-Za-z0-9.-]", "", s)) |>
  filter(s != "")
best_symbol <- votes |>
  count(gene_accession_id, s) |>
  mutate(score = n + grepl("^[A-Z0-9][a-z0-9.-]", s) / 2) |>   # tie-break: prefer title format (SOP)
  slice_max(score, by = gene_accession_id, with_ties = FALSE) |>
  select(gene_accession_id, best = s)
clean <- clean |>
  left_join(best_symbol, by = "gene_accession_id") |>
  mutate(gene_symbol = best) |> select(-best)

# alleles: rebuild as gene symbol + most common spelling part
clean <- clean |>
  mutate(insert = most_common(sub(".*<(.*)>.*", "\\1", allele_symbol)),
         allele_symbol = if_else(is.na(insert), NA, paste0(gene_symbol, "<", insert, ">"))) |>
  select(-insert)

# duplicate analysis IDs: keep the most complete copy of each
clean <- clean |>
  arrange(rowSums(is.na(clean))) |>
  distinct(analysis_id, .keep_all = TRUE)

# checks
colSums(is.na(clean))
nrow(clean)                                                   
sum(!grepl("^[A-Za-z0-9.-]+$", clean$gene_symbol))             
clean |> distinct(gene_accession_id, gene_symbol) |> count(gene_accession_id) |> filter(n > 1)  # expect 0 rows
sum(duplicated(clean$analysis_id))                             

#  Save the clean analysis table 
dir.create("data/clean", showWarnings = FALSE)
clean |> select(-file) |> write.csv("data/clean/analysis_clean.csv", row.names = FALSE)