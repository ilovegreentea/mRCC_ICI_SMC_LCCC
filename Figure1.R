library(maftools)
library(dplyr)
library(readr)

sample_annot <- tribble(
  ~Sample_ID, ~Patient_ID, ~Timepoint, ~Response,
  "D_23_00810_TS_WES", "RCC5", "T2", "Responder",
  "D_23_00811_TS_WES", "RCC7", "T0", "Responder",
  "D_23_00813_TS_WES", "RCC8", "T2", "Responder",
  "D_24_00121_TS_WES", "RCC10", "T2", "Non_responder",
  "D_23_00396_TS_WES", "RCC12", "T0", "Non_responder",
  "D_23_00397_TS_WES", "RCC13", "T0", "Non_responder",
  "D_23_00399_TS_WES", "RCC14", "T2", "Non_responder",
  "D_23_00401_TS_WES", "RCC15", "T0", "Responder",
  "D_23_00402_TS_WES", "RCC16", "T0", "Responder",
  "D_23_00403_TS_WES", "RCC17", "T0", "Responder",
  "D_23_00404_TS_WES", "RCC18", "T0", "Responder",
  "D_23_00405_TS_WES", "RCC19", "T0", "Responder",
  "D_23_00407_TS_WES", "RCC20", "T2", "Non_responder",
  "D_23_00408_TS_WES", "RCC21", "T0", "Non_responder",
  "D_23_00814_TS_WES", "RCC22", "T0", "Responder",
  "D_23_00815_TS_WES", "RCC23", "T2", "Responder",
  "D_23_00816_TS_WES", "RCC24", "T0", "Non_responder",
  "D_23_00817_TS_WES", "RCC25", "T2", "Non_responder",
  "D_23_00818_TS_WES", "RCC26", "T0", "Responder"
)
data_dir <- "C:/Users/gkmin/OneDrive/desktop/main_project/IO/script/hg38_maf/"
maf_files <- list.files(data_dir, full.names = TRUE, pattern = "*.maf$")

maf_list <- lapply(maf_files, read.maf)

merged_maf <- merge_mafs(maf_list)
library(data.table)

sample_annot_dt <- as.data.table(sample_annot)

setnames(sample_annot_dt, "Sample_ID", "Tumor_Sample_Barcode")

merged_maf@clinical.data <- sample_annot_dt
maf_filtered <- merged_maf

filtered_data <- maf_filtered@data %>%
  filter(
    n_alt_count == 0,            
    t_depth >= 20,               
    t_alt_count / t_depth >= 0.2, 
    FILTER == "PASS"            
  )

filtered_data <- filtered_data %>%
  filter(Variant_Classification %in% c(
    "Missense_Mutation",
    "Splice_Site",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "In_Frame_Ins",     
    "In_Frame_Del",    
    "Nonsense_Mutation"
  ))

maf_filtered@data <- filtered_data

oncoplot(maf_filtered, clinicalFeatures = "Response", sortByAnnotation = TRUE)

library(maftools)
library(dplyr)

setdiff(original_samples, remaining_samples)

filtered_df <- as.data.frame(
  maf_filtered@data %>%
    filter(!grepl("^MT-", Hugo_Symbol))
)


maf_filtered_nomt <- read.maf(
  maf = filtered_df,
  clinicalData = maf_filtered@clinical.data
)
maf_filtered_nomt@clinical.data

patient_colors <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(length(unique(maf_filtered_nomt@clinical.data$Patient_ID))),
  unique(maf_filtered_nomt@clinical.data$Patient_ID)
)
maf_filtered_nomt@clinical.data
oncoplot(
  maf = maf_filtered_nomt,
  clinicalFeatures = c("Response", "Timepoint", "Patient_ID"),
  sortByAnnotation = TRUE,
  annotationColor = list(
    Response = c(
      "Responder" = "#00BFC4",
      "Non_responder" = "#F8766D"
    ),
    Timepoint = c(
      "T0" = "#7CAE00",
      "T2" = "#C77CFF"
    ),
    Patient_ID = patient_colors
  )
)





# Prepare mutation data
mut_data <- as.data.frame(maf_obj@data) %>%
  mutate(
    Tumor_Sample_Barcode = as.character(Tumor_Sample_Barcode),
    Hugo_Symbol = as.character(Hugo_Symbol)
  ) %>%
  filter(
    Tumor_Sample_Barcode %in% clinical$Tumor_Sample_Barcode,
    !is.na(Hugo_Symbol),
    Hugo_Symbol != ""
  )

# Count unique mutated patients per gene
gene_counts <- mut_data %>%
  distinct(Tumor_Sample_Barcode, Hugo_Symbol) %>%
  count(Hugo_Symbol, name = "N_mutated") %>%
  arrange(desc(N_mutated))

# Restrict analysis to genes mutated in at least two patients
genes_to_test <- gene_counts %>%
  filter(N_mutated >= 2) %>%
  pull(Hugo_Symbol)

# Perform patient-level Fisher's exact tests
fisher_results <- map_dfr(genes_to_test, function(gene) {
  
  mutated_samples <- mut_data %>%
    filter(Hugo_Symbol == gene) %>%
    pull(Tumor_Sample_Barcode) %>%
    unique()
  
  tmp <- clinical %>%
    mutate(
      Mutation = ifelse(
        Tumor_Sample_Barcode %in% mutated_samples,
        "Mutated",
        "WT"
      )
    )
  
  r_mut <- sum(
    tmp$Response == "Responder" &
      tmp$Mutation == "Mutated"
  )
  
  r_wt <- sum(
    tmp$Response == "Responder" &
      tmp$Mutation == "WT"
  )
  
  nr_mut <- sum(
    tmp$Response == "Non_responder" &
      tmp$Mutation == "Mutated"
  )
  
  nr_wt <- sum(
    tmp$Response == "Non_responder" &
      tmp$Mutation == "WT"
  )
  
  tab <- matrix(
    c(
      r_mut,
      r_wt,
      nr_mut,
      nr_wt
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      Response = c("Responder", "Non_responder"),
      Mutation = c("Mutated", "WT")
    )
  )
  
  ft <- fisher.test(tab)
  
  tibble(
    Gene = gene,
    Responder_mutated = r_mut,
    Responder_total = r_mut + r_wt,
    Nonresponder_mutated = nr_mut,
    Nonresponder_total = nr_mut + nr_wt,
    Responder_frequency = r_mut / (r_mut + r_wt),
    Nonresponder_frequency = nr_mut / (nr_mut + nr_wt),
    Odds_ratio = unname(ft$estimate),
    CI_low = ft$conf.int[1],
    CI_high = ft$conf.int[2],
    P_value = ft$p.value
  )
})

# Multiple-testing correction
fisher_results <- fisher_results %>%
  mutate(
    FDR = p.adjust(P_value, method = "BH")
  ) %>%
  arrange(P_value)

# Create formatted table
fisher_results_formatted <- fisher_results %>%
  mutate(
    Responder = paste0(
      Responder_mutated,
      "/",
      Responder_total,
      " (",
      round(Responder_frequency * 100, 1),
      "%)"
    ),
    Non_responder = paste0(
      Nonresponder_mutated,
      "/",
      Nonresponder_total,
      " (",
      round(Nonresponder_frequency * 100, 1),
      "%)"
    ),
    Odds_ratio = round(Odds_ratio, 3),
    CI_low = round(CI_low, 3),
    CI_high = round(CI_high, 3),
    P_value = signif(P_value, 3),
    FDR = signif(FDR, 3)
  ) %>%
  select(
    Gene,
    Responder,
    Non_responder,
    Odds_ratio,
    CI_low,
    CI_high,
    P_value,
    FDR
  )

print(fisher_results_formatted)
