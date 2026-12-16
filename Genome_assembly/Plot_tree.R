#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggtree)
  library(ggplot2)
  library(optparse)
  library(dplyr)
  library(stringr)
  library(ggnewscale)
  library(ape)
})

option_list <- list(
  make_option(c("-t", "--treefile"), type="character", default=NULL, help="Path to .treefile"),
  make_option(c("-g", "--genome_list"), type="character", default=NULL, help="Path to file containing strain names"),
  make_option(c("-a", "--ani_list"), type="character", default=NULL, help="Path to file containing average nucleotide identities"),
  make_option(c("-d", "--ddh_file"), type="character", default=NULL, help="Path to file containing DDH values (from GGDC)"),
  make_option(c("-q", "--query_strain"), type="character", default=NULL, help="Name of query strain whose genome was assembled"),
  make_option(c("-o", "--output"), type="character", default=".", help="Path to output directory")
)
opt <- parse_args(OptionParser(option_list=option_list))

dir.create(opt$output, showWarnings = FALSE, recursive = TRUE)

genomes <- read.table(opt$genome_list, header = FALSE, col.names = c("TipLabel", "FilePath"))
genomes <- genomes %>%
  mutate(GCF_ID = str_extract(FilePath, "GCF_[0-9]+\\.[0-9]+"))

ani_data <- read.table(opt$ani_list, header = FALSE, col.names = c("Query", "RefPath", "ANI", "Fragments", "Ortho_matches"))
ani_data <- ani_data %>%
  mutate(GCF_ID = str_extract(RefPath, "GCF_[0-9]+\\.[0-9]+"))

merged_data <- genomes %>%
  left_join(ani_data, by = "GCF_ID") %>%
  select(TipLabel, ANI) %>%
  distinct(TipLabel, .keep_all = TRUE)

merged_data$ANI[merged_data$TipLabel == opt$query_strain] <- 100

ani_matrix <- data.frame("ANI" = merged_data$ANI)
rownames(ani_matrix) <- merged_data$TipLabel

ddh_raw <- read.csv(opt$ddh_file, header = FALSE, skip = 1, stringsAsFactors = FALSE)

colnames(ddh_raw) <- c(
  "Query", "Reference",
  "F1_DDH", "F1_CI", "F1_Distance", "F1_Prob",
  "F2_DDH", "F2_CI", "F2_Distance", "F2_Prob",
  "F3_DDH", "F3_CI", "F3_Distance", "F3_Prob",
  "GC_diff"
)

ddh_raw <- ddh_raw %>% filter(F1_DDH != "DDH")

ddh_data <- ddh_raw %>%
  mutate(
    GCF_ID = str_extract(Reference, "GCF_[0-9]+\\.[0-9]+"),
    F2_DDH  = as.numeric(F2_DDH)
  ) %>%
  select(GCF_ID, F2_DDH)

merged_ddh <- genomes %>%
  left_join(ddh_data, by = "GCF_ID") %>%
  select(TipLabel, F2_DDH) %>%
  distinct(TipLabel, .keep_all = TRUE)

merged_ddh$F2_DDH[merged_ddh$TipLabel == opt$query_strain] <- 100
 
ddh_matrix <- data.frame("DDH" = merged_ddh$F2_DDH)
rownames(ddh_matrix) <- merged_ddh$TipLabel

tree <- read.tree(opt$treefile)

tree_view_filename_pdf <- file.path(opt$output, paste0(opt$query_strain, "_phylo_tree.pdf"))
tree_view_filename_svg <- file.path(opt$output, paste0(opt$query_strain, "_phylo_tree.svg"))

p <- ggtree(tree, linewidth=1, branch.length='none') +
    geom_text(aes(x=branch, label=ifelse(is.na(branch.length), "", round(branch.length, 5))), 
              vjust=-0.6, size=6, color="black") +
    geom_text2(aes(subset = !isTip, label = label), 
               color = "red", size = 6, vjust = -0.5, hjust = -0.2, na.rm = TRUE) +
    geom_tiplab(aes(label = gsub("_", " ", label)), size=8, offset=0.1) +
    scale_x_continuous(expand = expansion(add = c(0, 0.5)))

max_chars <- max(nchar(gsub("_", " ", tree$tip.label)))
ani_vals  <- ani_matrix$ANI[!is.na(ani_matrix$ANI)]
ddh_vals  <- ddh_matrix$DDH[!is.na(ddh_matrix$DDH)]

x_min <- min(p$data$x, na.rm = TRUE)
x_max <- max(p$data$x, na.rm = TRUE)
x_range <- x_max - x_min

hm_width <- 0.15
ani_offset <- max_chars * 0.15
ddh_offset <- ani_offset + max(1.5, hm_width * x_range + 0.5)

ani_x_center <- x_max + ani_offset + (hm_width * x_range) / 2
ddh_x_center <- x_max + ddh_offset + (hm_width * x_range) / 2

p1 <- gheatmap(p, ani_matrix,
               offset            = ani_offset,
               width             = hm_width,
               colnames          = TRUE,
               colnames_position = "top",
               font.size         = 10,
               hjust             = 0.5,
               color             = "black",
               low               = "goldenrod",
               high              = "purple1") +
    scale_fill_gradient(
        name     = "ANI (%)",
        low      = "goldenrod",
        high     = "purple1",
        limits   = c(min(ani_vals), max(ani_vals)),
        na.value = "grey90"
    )

p2 <- p1 + new_scale_fill()

p_final <- gheatmap(p2, ddh_matrix,
                    offset            = ddh_offset,
                    width             = hm_width,
                    colnames          = TRUE,
                    colnames_position = "top",
                    font.size         = 10,
                    hjust             = 0.5,
                    color             = "black",
                    low               = "gray58",
                    high              = "firebrick") +
    scale_fill_gradient(
        name     = "DDH (%)",
        low      = "gray58",
        high     = "firebrick",
        limits   = c(min(ddh_vals), max(ddh_vals)),
        na.value = "grey90"
    ) +
    hexpand(0.1) +
    theme(
        legend.position   = "right",
        legend.title      = element_text(size = 22, face = "bold"),
        legend.text       = element_text(size = 20),
        legend.key.width  = unit(1.2, "cm"),
        legend.key.height = unit(3.5, "cm"),
        legend.spacing.y  = unit(1.0, "cm")
    )

tile_idx <- which(sapply(p_final$layers, function(l) inherits(l$geom, "GeomTile")))

if (length(tile_idx) >= 2) {
  ani_x_center <- mean(p_final$layers[[tile_idx[1]]]$data$x, na.rm = TRUE)
  ddh_x_center <- mean(p_final$layers[[tile_idx[2]]]$data$x, na.rm = TRUE)
} else {
  ani_x_center <- x_max + ani_offset + (hm_width * x_range) / 2
  ddh_x_center <- x_max + ddh_offset + (hm_width * x_range) / 2
}

tree_dat <- p_final$data %>% filter(isTip == TRUE) %>% select(label, y)

ani_text_df <- tree_dat %>%
  inner_join(merged_data, by = c("label" = "TipLabel")) %>%
  filter(!is.na(ANI)) %>%
  mutate(x = ani_x_center)

ddh_text_df <- tree_dat %>%
  inner_join(merged_ddh, by = c("label" = "TipLabel")) %>%
  filter(!is.na(F2_DDH)) %>%
  mutate(x = ddh_x_center)

p_final <- p_final +
  geom_text(data = ani_text_df, aes(x = x, y = y, label = round(ANI, 2)), 
            size = 6.5, fontface = "bold", color = "black", 
            hjust = 0.5, vjust = 0.5, inherit.aes = FALSE) +
  geom_text(data = ddh_text_df, aes(x = x, y = y, label = round(F2_DDH, 2)), 
            size = 6.5, fontface = "bold", color = "black", 
            hjust = 0.5, vjust = 0.5, inherit.aes = FALSE)

pdf(file=tree_view_filename_pdf, width=24, height=25)
print(p_final)
invisible(dev.off())

svg(file=tree_view_filename_svg, width=24, height=25)
print(p_final)
invisible(dev.off())