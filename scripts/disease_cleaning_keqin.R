# Group2 - Disease Information Data Cleaning and Analysis

# 1. Import original data 

input_file <- file.choose()

disease_data <- read.delim(
  input_file,
  skip = 18,
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  fill = TRUE
)

# Assign column names
colnames(disease_data) <- c(
  "Human_Gene_Symbol",
  "Human_Gene_Name",
  "HGNC_ID",
  "DO_Term_Name",
  "DO_Term_ID",
  "Mouse_Genotype_IDs",
  "Mouse_Gene",
  "MGI_Mouse_Gene_ID"
)

# Save results in the same folder as the original file
output_dir <- dirname(input_file)

# Check original data
dim(disease_data)
head(disease_data)
str(disease_data)


# 2. Data cleaning 

disease_clean <- disease_data

# Convert empty Mouse Genotype IDs into NA
disease_clean$Mouse_Genotype_IDs[
  trimws(disease_clean$Mouse_Genotype_IDs) == ""
] <- NA

# Check missing values
colSums(is.na(disease_clean))

# Check dimensions after cleaning
dim(disease_clean)

# Export cleaned data
write.csv(
  disease_clean,
  file.path(output_dir, "Disease_information_clean.csv"),
  row.names = FALSE
)


# 3. Data quality checks 

# Check duplicated rows
sum(duplicated(disease_clean))

# Check empty strings
sapply(disease_clean, function(x) {
  sum(trimws(x) == "", na.rm = TRUE)
})

# Check ID formats
sum(!grepl("^DOID:[0-9]+$", disease_clean$DO_Term_ID))
sum(!grepl("^HGNC:[0-9]+$", disease_clean$HGNC_ID))
sum(!grepl("^MGI:[0-9]+$", disease_clean$MGI_Mouse_Gene_ID))


# 4. Analyse MGI IDs 

valid_genotype <- disease_clean$Mouse_Genotype_IDs[
  !is.na(disease_clean$Mouse_Genotype_IDs)
]

all_mgi_ids <- unlist(
  strsplit(valid_genotype, "\\|")
)

all_mgi_ids <- trimws(all_mgi_ids)

# Total and unique MGI IDs
length(all_mgi_ids)
length(unique(all_mgi_ids))

# Check invalid MGI ID formats
sum(!grepl("^MGI:[0-9]+$", all_mgi_ids))

# Count MGI ID frequencies
mgi_frequency <- sort(
  table(all_mgi_ids),
  decreasing = TRUE
)

head(mgi_frequency, 20)


# 5. Analyse mouse genes and disease associations 

mouse_gene_disease <- aggregate(
  DO_Term_ID ~ Mouse_Gene,
  data = disease_clean,
  FUN = function(x) length(unique(x))
)

# Rename the count column
colnames(mouse_gene_disease) <- c(
  "Mouse_Gene",
  "Number_of_Disease_Terms"
)

# Sort from highest to lowest
mouse_gene_disease <- mouse_gene_disease[
  order(
    mouse_gene_disease$Number_of_Disease_Terms,
    decreasing = TRUE
  ),
]

# Number of different mouse genes
nrow(mouse_gene_disease)

# Top 20 mouse genes
top20_genes <- head(mouse_gene_disease, 20)

print(top20_genes)

# Export summary and Top 20 results
write.csv(
  mouse_gene_disease,
  file.path(output_dir, "Mouse_Gene_Disease_Summary.csv"),
  row.names = FALSE
)

write.csv(
  top20_genes,
  file.path(output_dir, "Top20_Mouse_Genes.csv"),
  row.names = FALSE
)


# 6. Descriptive statistics 

summary(mouse_gene_disease$Number_of_Disease_Terms)

# Genes associated with only one disease
sum(mouse_gene_disease$Number_of_Disease_Terms == 1)

# Percentage associated with only one disease
mean(mouse_gene_disease$Number_of_Disease_Terms == 1) * 100

# Percentage associated with three or fewer diseases
mean(mouse_gene_disease$Number_of_Disease_Terms <= 3) * 100


# 7. Plot Top 20 mouse genes 

png(
  file.path(output_dir, "Top20_Mouse_Genes.png"),
  width = 2400,
  height = 1600,
  res = 300
)

par(mar = c(5, 7, 4, 4))

bp <- barplot(
  top20_genes$Number_of_Disease_Terms,
  names.arg = top20_genes$Mouse_Gene,
  horiz = TRUE,
  las = 1,
  col = "lightblue",
  main = "Top 20 Mouse Genes Associated with Diseases",
  xlab = "Number of Different Disease Terms",
  xlim = c(0, max(top20_genes$Number_of_Disease_Terms) * 1.15)
)

text(
  x = top20_genes$Number_of_Disease_Terms,
  y = bp,
  labels = top20_genes$Number_of_Disease_Terms,
  pos = 4,
  cex = 0.8
)

dev.off()


# 8. Plot disease association distribution 

png(
  file.path(output_dir, "Disease_Association_Distribution.png"),
  width = 2400,
  height = 1600,
  res = 300
)

hist(
  mouse_gene_disease$Number_of_Disease_Terms,
  breaks = 30,
  col = "lightblue",
  main = "Distribution of Disease Associations per Mouse Gene",
  xlab = "Number of Different Disease Terms",
  ylab = "Number of Mouse Genes"
)

dev.off()


# 9. Check exported files 

list.files(
  output_dir,
  pattern = "\\.(csv|png)$"
)

# End of analysis
