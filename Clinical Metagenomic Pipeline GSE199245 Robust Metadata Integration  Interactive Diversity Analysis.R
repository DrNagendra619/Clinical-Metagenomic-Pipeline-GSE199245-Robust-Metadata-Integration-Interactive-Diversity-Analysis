# ==============================================================================
# TITLE: Clinical Metagenomic Pipeline: GSE199245 (MET4-IO Trial)
# DATASET: First-in-class microbial ecosystem therapeutics 4 (MET4) in combination 
#          with immune checkpoint inhibitors in patients with advanced solid tumours
# ACCESSION: GSE199245 (Human Feces Metagenome)
# OUTPUT: D:/DOWNLOADS (Images, HTML, CSV)
# ==============================================================================

# ------------------------------------------------------------------------------
# STEP 1: SETUP
# ------------------------------------------------------------------------------
gse_id <- "GSE199245"
output_dir <- "D:/DOWNLOADS" 
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
options(timeout = 600)

library(phyloseq)
library(ggplot2)
library(vegan)
library(plotly)      
library(DT)          
library(htmlwidgets)

# ------------------------------------------------------------------------------
# STEP 2: LOAD COUNT DATA
# ------------------------------------------------------------------------------
message("Step 2: Loading Count Data...")
url_merged <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199245/suppl/GSE199245_MET4IO_NCBI_merged.csv.gz"
dest_merged <- file.path(output_dir, paste0(gse_id, "_merged.csv.gz"))

if (!file.exists(dest_merged)) download.file(url_merged, dest_merged, mode = "wb", quiet = TRUE)

# Load data
raw_counts <- read.csv(dest_merged, row.names = 1, check.names = FALSE)

# Separate Counts from Taxonomy Columns
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
tax_data <- raw_counts[, colnames(raw_counts) %in% tax_cols]
count_data <- raw_counts[, !colnames(raw_counts) %in% tax_cols]

message("   [OK] Counts loaded: ", ncol(count_data), " samples.")

# ------------------------------------------------------------------------------
# STEP 3: LOAD & CLEAN METADATA
# ------------------------------------------------------------------------------
message("Step 3: Loading & Cleaning Metadata...")
url_matrix <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199245/matrix/GSE199245_series_matrix.txt.gz"
dest_matrix <- file.path(output_dir, paste0(gse_id, "_matrix.txt.gz"))
if (!file.exists(dest_matrix)) download.file(url_matrix, dest_matrix, mode = "wb", quiet = TRUE)

# Parse metadata lines
matrix_lines <- readLines(gzfile(dest_matrix))
title_line <- grep("!Sample_title", matrix_lines, value = TRUE)
geo_accession_line <- grep("!Sample_geo_accession", matrix_lines, value = TRUE)

# Data Cleaning: Remove tabs and quotes to prevent ID mismatch
clean_titles <- gsub("\"", "", gsub("!Sample_title\t", "", title_line))
sample_titles <- unlist(strsplit(clean_titles, "\t"))

clean_ids <- gsub("\"", "", gsub("!Sample_geo_accession\t", "", geo_accession_line))
geo_ids <- unlist(strsplit(clean_ids, "\t"))

meta_df <- data.frame(GEO_ID = geo_ids, Title = sample_titles)

# ------------------------------------------------------------------------------
# STEP 4: BRIDGE IDs (Linking Counts to Metadata)
# ------------------------------------------------------------------------------
message("Step 4: Linking Clinical Data to Microbiome Data...")

# 1. Extract Patient ID from Metadata Titles (e.g. "MET4-A-001 Screening" -> "A-001")
meta_df$PatientID <- sub(".*(A-\\d+).*", "\\1", meta_df$Title)

# 2. Extract Patient ID from Count Column Names (e.g. "A001_181219" -> "A-001")
clean_count_names <- colnames(count_data)
patient_id_from_counts <- sub("^([A-Z])(\\d+)_.*", "\\1-\\2", clean_count_names)

# 3. Match IDs
final_counts <- count_data
# Create a clean metadata frame for the count columns
clinical_meta <- data.frame(row.names = colnames(final_counts))
clinical_meta$PatientID <- patient_id_from_counts
clinical_meta$SampleID <- colnames(final_counts)

message("   [SUCCESS] Bridge established.")

# ------------------------------------------------------------------------------
# STEP 5: ASSIGN CLINICAL GROUPS
# ------------------------------------------------------------------------------
# Define TimePoints in the master metadata based on study design
meta_df$TimePoint <- "Other"
meta_df$TimePoint[grep("Screening", meta_df$Title, ignore.case = TRUE)] <- "Baseline"
meta_df$TimePoint[grep("Day", meta_df$Title, ignore.case = TRUE)]       <- "During_Tx"
meta_df$TimePoint[grep("Week", meta_df$Title, ignore.case = TRUE)]      <- "Post_Tx"
meta_df$TimePoint[grep("Wk", meta_df$Title, ignore.case = TRUE)]        <- "Post_Tx"

# Map these back to the count data samples
clinical_meta$TimePoint <- "Unknown"
for(i in 1:nrow(clinical_meta)) {
  pid <- clinical_meta$PatientID[i]
  match_idx <- which(meta_df$PatientID == pid)
  if(length(match_idx) > 0) {
    clinical_meta$TimePoint[i] <- as.character(meta_df$TimePoint[match_idx[1]]) 
  }
}
clinical_meta$TimePoint <- factor(clinical_meta$TimePoint, levels = c("Baseline", "During_Tx", "Post_Tx", "Other", "Unknown"))

# ------------------------------------------------------------------------------
# STEP 6: RUN PHYLOSEQ ANALYSIS
# ------------------------------------------------------------------------------
message("Step 6: Running Analysis...")

# 1. Numeric Validation (Ensure matrix contains only numbers)
is_numeric_col <- sapply(final_counts, is.numeric)
final_counts_clean <- final_counts[, is_numeric_col]

# 2. OTU Table
OTU <- otu_table(as.matrix(final_counts_clean), taxa_are_rows = TRUE)

# 3. Taxonomy
if (ncol(tax_data) > 0) {
  TAX <- tax_table(as.matrix(tax_data))
} else {
  tax_mat <- matrix(NA, nrow = nrow(final_counts_clean), ncol = 2)
  rownames(tax_mat) <- rownames(final_counts_clean)
  colnames(tax_mat) <- c("Phylum", "Genus")
  tax_mat[,1] <- "Bacteria"; tax_mat[,2] <- paste0("ASV_", rownames(final_counts_clean))
  TAX <- tax_table(tax_mat)
}

# 4. Merge
physeq <- phyloseq(OTU, TAX, sample_data(clinical_meta))

# 5. Filter (Top 2000 most abundant taxa)
top_taxa <- names(sort(taxa_sums(physeq), decreasing = TRUE)[1:2000])
physeq_filt <- prune_taxa(top_taxa, physeq)
physeq_rel <- transform_sample_counts(physeq_filt, function(x) x / sum(x))

message("   [OK] Phyloseq Object Created. Samples: ", nsamples(physeq))

# ------------------------------------------------------------------------------
# STEP 7: GENERATE PLOTS
# ------------------------------------------------------------------------------
message("Step 7: Generating Plots...")

# Alpha Diversity
p_alpha <- plot_richness(physeq_filt, measures = c("Shannon", "Observed"), x = "PatientID") + 
  geom_point(aes(color = TimePoint), size=3) + 
  theme(axis.text.x = element_blank()) +
  ggtitle("Alpha Diversity: Baseline vs Treatment (GSE199245)")
ggsave(file.path(output_dir, "01_Alpha_Diversity.png"), p_alpha, width=12, height=8)
saveWidget(ggplotly(p_alpha), file.path(output_dir, "01_Alpha_Diversity.html"))

# PCoA
ord <- ordinate(physeq_rel, method = "PCoA", distance = "bray")
p_beta <- plot_ordination(physeq_rel, ord, color = "TimePoint") + 
  geom_point(size=3) + 
  stat_ellipse(type = "norm", linetype = 2) + 
  ggtitle("PCoA: Microbiome Shift (GSE199245)") + theme_bw()
ggsave(file.path(output_dir, "02_PCoA.png"), p_beta, width=10, height=8)
saveWidget(ggplotly(p_beta), file.path(output_dir, "02_PCoA.html"))

# Bar Plot (Phylum Level)
physeq_phylum <- tax_glom(physeq_rel, taxrank = "Phylum")
p_bar <- plot_bar(physeq_phylum, fill = "Phylum", x="PatientID") + 
  geom_bar(stat="identity") + 
  facet_grid(~TimePoint, scales="free_x") +
  theme(axis.text.x = element_blank()) +
  ggtitle("Composition by TimePoint (GSE199245)")
ggsave(file.path(output_dir, "03_Barplot.png"), p_bar, width=12, height=8)
saveWidget(ggplotly(p_bar), file.path(output_dir, "03_Barplot.html"))

# Heatmap
top20 <- names(sort(taxa_sums(physeq_rel), decreasing = TRUE)[1:20])
p_heat <- plot_heatmap(prune_taxa(top20, physeq_rel), taxa.label="Genus") + 
  ggtitle("Top 20 Genera Heatmap (GSE199245)")
ggsave(file.path(output_dir, "04_Heatmap.png"), p_heat, width=12, height=8)

# Export Data
write.csv(as.data.frame(otu_table(physeq_filt)), file.path(output_dir, "GSE199245_OTU_Clean.csv"))

message("=========================================")
message("ANALYSIS COMPLETE. Files in D:/DOWNLOADS")
message("=========================================")
