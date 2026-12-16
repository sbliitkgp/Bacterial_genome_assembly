#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(stringr)
  library(tidyr)
})

option_list <- list(
  make_option(c("-c", "--cog_dir"),  type="character", default='.', help="Path to COGclassifier files"),
  make_option(c("-p", "--pangenome_cog"),  type="character", default='.', help="Path to COGclassifier files for entire pangenome"),
  make_option(c("-m", "--matrix"),  type="character", default='.', help="Path to gene presence-absence matrix for pangenome"),
  make_option(c("-o", "--output"),  type="character", default='.', help="Path to store output files")
)
opt <- parse_args(OptionParser(option_list=option_list))

matrix_data  <- read_csv(opt$matrix, show_col_types = FALSE)
fixed_cols   <- 14
all_strains  <- colnames(matrix_data)[(fixed_cols + 1):ncol(matrix_data)]
display_names <- gsub("_", " ", all_strains)

# COG per genome count

cog_data_list <- lapply(seq_along(all_strains), function(i) {
  cog_path <- file.path(opt$cog_dir, paste0(all_strains[i], "_counts.tsv"))
  
  if (file.exists(cog_path)) {
    df <- read_tsv(cog_path, show_col_types = FALSE)
    df$Genome <- display_names[i]
    return(df)
  } else {
    warning(paste(" -> File not found for strain:", all_strains[i]))
    return(NULL)
  }
})

combined_df <- bind_rows(cog_data_list)
combined_df$COUNT[combined_df$COUNT == 0] <- NA

combined_df <- combined_df %>%
  arrange(GROUP, LETTER) %>%
  mutate(DESCRIPTION = factor(DESCRIPTION, levels = rev(unique(DESCRIPTION))))

combined_df$Genome <- factor(combined_df$Genome, levels = display_names)

bubble_plot <- ggplot(combined_df, aes(x = Genome, y = DESCRIPTION, size = COUNT)) +
  geom_point(alpha = 0.85, na.rm = TRUE, color = "dodgerblue4") +
  scale_size_area(max_size = 18, name = "Gene Count") +
  labs(
    x = "Genome",
    y = "COG Functional Category"
  ) + 
  theme_minimal() +
  theme(
    plot.title = element_blank(),
    axis.text.x = element_text(size = 35, color = "black", angle = 60, hjust = 1, vjust = 1, margin = margin(t = -10)),
    axis.text.y = element_text(size = 32),
    axis.title.x = element_text(size = 38, face = "bold", margin = margin(t = 15)),
    axis.title.y = element_text(size = 35, face = "bold", margin = margin(r = 15)),
    legend.title = element_text(size = 30, face = "bold"),
    legend.text = element_text(size = 28),
    legend.position = "right",
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey80", linetype = "dotted")
  )

cog_all_filename_pdf <- file.path(opt$output, "COG_Bubble_Plot.pdf")
cog_all_filename_svg <- file.path(opt$output, "COG_Bubble_Plot.svg")

pdf(file = cog_all_filename_pdf, width = 30, height = 40)
print(bubble_plot)
invisible(dev.off())

svg(file = cog_all_filename_svg, width = 30, height = 40)
print(bubble_plot)
invisible(dev.off())

# COG pangenome distribution

cog_data <- read_tsv(opt$pangenome_cog, show_col_types = FALSE)

pangenome_classes <- matrix_data %>%
  select(Gene, Partition = `Non-unique Gene name`)

merged_data <- pangenome_classes %>%
  left_join(cog_data, by = c("Gene" = "QUERY_ID")) %>%
  filter(!is.na(COG_LETTER))

merged_data <- merged_data %>%
  mutate(COG_LETTER = strsplit(as.character(COG_LETTER), "")) %>%
  tidyr::unnest(COG_LETTER)

letter_desc_map <- cog_data %>%
  distinct(COG_LETTER, COG_DESCRIPTION)

plot_data <- merged_data %>%
  group_by(Partition, COG_LETTER) %>%
  summarise(Count = n(), .groups = 'drop') %>%
  group_by(Partition) %>%
  mutate(Percentage = (Count / sum(Count)) * 100) %>%
  ungroup() %>%
  left_join(letter_desc_map, by = "COG_LETTER")

desc_order <- letter_desc_map %>%
  arrange(COG_LETTER) %>%
  pull(COG_DESCRIPTION)

plot_data$COG_DESCRIPTION <- factor(plot_data$COG_DESCRIPTION, levels = desc_order)
plot_data$Partition <- factor(plot_data$Partition, levels = c("persistent", "shell", "cloud"))

func_plot <- ggplot(plot_data, aes(x = COG_DESCRIPTION, y = Percentage, fill = Partition)) +
        geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
        scale_fill_manual(values = c("persistent" = "firebrick3", 
                                    "shell" = "darkgoldenrod2", 
                                    "cloud" = "dodgerblue3")) +
        theme_minimal() +
        labs(
          x = "COG Categories",
          y = "% Gene Families",
          fill = "Pangenome\nPartition"
        ) +
        theme(
          axis.text.x = element_text(size = 50, color = "black", angle = 75, hjust = 1, vjust = 1, margin = margin(t = -10)),
          axis.text.y = element_text(size = 50),
          axis.title.x = element_text(size = 70, face = "bold", margin = margin(t = 15)),
          axis.title.y = element_text(size = 70, face = "bold", margin = margin(r = 15)),
          legend.title = element_text(size = 60, face = "bold"),
          legend.text = element_text(size = 60),
          legend.position = "top",
          panel.grid.major.x = element_blank()
        )

cog_dist_filename_pdf <- file.path(opt$output, "COG_pangenome_distribution.pdf")
cog_dist_filename_svg <- file.path(opt$output, "COG_pangenome_distribution.svg")

pdf(file = cog_dist_filename_pdf, width = 50, height = 40)
print(func_plot)
invisible(dev.off())

svg(file = cog_dist_filename_svg, width = 50, height = 40)
print(func_plot)
invisible(dev.off())